"""Build the conventional high-recall, three-reference-external draft layer.

This module follows the draft-first reconstruction convention: standard KO to
reaction mappings are sufficient to retain a candidate in the knowledgebase,
while chemistry, GPR logic, identity, and direction uncertainty control whether
the reaction is simulation-active.  The stricter external chemistry patch is a
curated subset, not an admission gate for this layer.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Iterable

from gsmm.model_build.external_chemistry_patch import (
    _compound_alias_indexes,
    _compatible_union_metabolites,
    _generic_compounds,
    _metabolite_from_seed,
    aliases,
    canonical_stoichiometry,
    parse_rhea_equation,
    serialize_stoichiometry,
    split_values,
    union_chemistry_index,
)
from gsmm.qa.sbml import audit_sbml_fbc_roundtrip, sha256_file, write_json
from gsmm.reaction_mapping.external_chemistry import (
    balance_reaction,
    load_modelseed_compounds,
    parse_stoichiometry,
)
from gsmm.reaction_mapping.resources import load_modelseed_reactions, load_rhea_records


REACTION_LEDGER_FIELDS = (
    "kegg_reaction_id", "model_reaction_id", "name", "chemistry_input_state",
    "chemistry_source", "database_reaction_ids", "ko_ids", "candidate_gene_ids",
    "proposed_gpr", "gpr_status", "compartment", "stoichiometry",
    "mass_balance_status", "charge_balance_status", "direction_policy",
    "lower_bound", "upper_bound", "confidence_0_4", "review_status",
    "simulation_active", "curated_subset", "duplicate_of", "reason",
    "evidence_refs",
)
METABOLITE_LEDGER_FIELDS = (
    "model_metabolite_id", "modelseed_compound_id", "compartment", "name",
    "formula", "charge", "kegg_compound_ids", "chebi_ids", "inchikey",
    "reaction_ids", "simulation_active_reaction_count", "confidence_0_4",
    "review_status", "simulation_active", "reason", "source",
)
GPR_LEDGER_FIELDS = (
    "decision_id", "kegg_reaction_id", "model_reaction_id", "ko_ids",
    "ko_gene_groups", "candidate_gene_ids", "proposed_gpr", "gpr_status",
    "confidence_0_4", "review_status", "simulation_active", "curated_subset",
    "reason", "evidence_refs",
)
RHEA_CROSSWALK_FIELDS = (
    "kegg_reaction_id", "rhea_master_id", "rhea_equation", "chebi_ids",
    "modelseed_compound_ids", "crosswalk_state", "mass_balance_status",
    "charge_balance_status", "reason",
)

COMPLEX_MARKER = re.compile(
    r"\b(?:subunit|component\s+[A-Za-z0-9]+|alpha\s+chain|beta\s+chain|"
    r"gamma\s+chain|delta\s+chain)\b",
    re.I,
)
COMPARTMENT_MAP = {
    "cytosol": "c",
    "mitochondrion": "m",
    "peroxisome": "x",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [
            {key: (value or "").strip() for key, value in row.items()}
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def write_tsv(path: Path, rows: list[dict[str, object]], fields: Iterable[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(fields), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _direction_bounds(
    reaction: dict[str, str],
    exact_records: list[dict[str, str]],
) -> tuple[float, float, str, bool]:
    """Retain balanced chemistry even when database direction is unresolved."""
    directions = {row.get("reversibility", "") for row in exact_records}
    value = reaction.get("reversibility", "")
    if len(directions) > 1:
        return -1000.0, 1000.0, "conflicting_ModelSEED_direction_priors", True
    if value == "=":
        return -1000.0, 1000.0, "ModelSEED_reversible_database_prior", False
    if value == ">":
        return 0.0, 1000.0, "ModelSEED_forward_database_prior", False
    if value == "<":
        return -1000.0, 0.0, "ModelSEED_reverse_database_prior", False
    return -1000.0, 1000.0, "ModelSEED_direction_unresolved_reversible_draft", True


def _chemistry_candidates(
    audit_rows: list[dict[str, str]],
    reaction_by_id: dict[str, dict[str, str]],
    reaction_by_kegg: dict[str, list[dict[str, str]]],
    compounds: dict[str, dict[str, str]],
    rhea_records: dict[str, dict[str, str]],
    chebi_to_seed: dict[str, set[str]],
) -> tuple[dict[str, dict[str, object]], list[dict[str, str]]]:
    candidates: dict[str, dict[str, object]] = {}
    crosswalk_rows: list[dict[str, str]] = []
    for source in audit_rows:
        kegg_id = source["kegg_reaction_id"]
        if source["chemistry_state"] == "A_balanced_database_chemistry_candidate":
            reaction = reaction_by_id.get(source["selected_modelseed_reaction_id"])
            if not reaction:
                candidates[kegg_id] = {"failure": "selected_modelseed_record_missing"}
                continue
            stoichiometry = parse_stoichiometry(reaction["stoichiometry"])
            mass, charge, unresolved = balance_reaction(reaction, compounds)
            if unresolved or mass != "balanced" or charge != "balanced":
                candidates[kegg_id] = {"failure": "modelseed_balance_recheck_failed"}
                continue
            signature = canonical_stoichiometry(stoichiometry)
            exact_records = [
                row for row in reaction_by_kegg.get(kegg_id, [])
                if canonical_stoichiometry(parse_stoichiometry(row["stoichiometry"]))
                == signature
            ]
            lower, upper, direction, direction_review = _direction_bounds(
                reaction, exact_records
            )
            candidates[kegg_id] = {
                "source": "ModelSEED_v1.1.2_KEGG_exact_alias",
                "database_ids": sorted({row["id"] for row in exact_records})
                or [reaction["id"]],
                "name": reaction.get("name", "") or kegg_id,
                "stoichiometry": stoichiometry,
                "mass": mass,
                "charge": charge,
                "lower": lower,
                "upper": upper,
                "direction": direction,
                "direction_review": direction_review,
                "reaction_record": reaction,
            }
            continue

        if source["chemistry_state"] != "B_Rhea_curated_requires_compound_crosswalk":
            candidates[kegg_id] = {"failure": "chemistry_unresolved_no_computable_stoichiometry"}
            continue

        resolved = []
        for rhea_id in split_values(source["rhea_master_ids"]):
            record = rhea_records.get(rhea_id, {})
            equation = record.get("EQUATION", "")
            stoichiometry, chebi_ids, reason = parse_rhea_equation(
                equation, chebi_to_seed
            )
            mass = charge = "unresolved"
            if stoichiometry:
                synthetic = {
                    "stoichiometry": ";".join(
                        f'{coefficient}:{compound_id}:0:""'
                        for coefficient, compound_id in stoichiometry
                    )
                }
                mass, charge, unresolved = balance_reaction(synthetic, compounds)
                if unresolved:
                    reason = "crosswalk_compound_formula_or_charge_unresolved"
                elif mass != "balanced" or charge != "balanced":
                    reason = "rhea_crosswalk_mass_or_charge_unbalanced"
                else:
                    resolved.append((rhea_id, record, stoichiometry))
            crosswalk_rows.append({
                "kegg_reaction_id": kegg_id,
                "rhea_master_id": rhea_id,
                "rhea_equation": equation,
                "chebi_ids": ";".join(chebi_ids),
                "modelseed_compound_ids": ";".join(
                    sorted({compound for _, compound in stoichiometry})
                ),
                "crosswalk_state": (
                    "resolved_balanced" if stoichiometry and mass == "balanced"
                    and charge == "balanced" else "disabled_unresolved"
                ),
                "mass_balance_status": mass,
                "charge_balance_status": charge,
                "reason": reason,
            })
        signatures = {canonical_stoichiometry(row[2]) for row in resolved}
        if not resolved:
            candidates[kegg_id] = {
                "failure": "rhea_chebi_crosswalk_not_unique_balanced"
            }
        elif len(signatures) != 1:
            candidates[kegg_id] = {
                "failure": "multiple_rhea_masters_nonidentical_chemistry"
            }
        else:
            candidates[kegg_id] = {
                "source": "Rhea_141_master_unique_ChEBI_ModelSEED_crosswalk",
                "database_ids": sorted(row[0] for row in resolved),
                "name": resolved[0][1].get("DEFINITION", "") or kegg_id,
                "stoichiometry": resolved[0][2],
                "mass": "balanced",
                "charge": "balanced",
                "lower": -1000.0,
                "upper": 1000.0,
                "direction": "Rhea_master_direction_neutral_reversible_draft",
                "direction_review": True,
                "reaction_record": resolved[0][1],
            }
    return candidates, crosswalk_rows


def _ko_gene_groups(
    source: dict[str, str],
    mapping_index: dict[tuple[str, str], set[str]],
) -> dict[str, list[str]]:
    kegg_id = source["kegg_reaction_id"]
    fallback = set(split_values(source["gene_ids"]))
    groups = {}
    for ko_id in split_values(source["ko_ids"]):
        genes = sorted(mapping_index.get((kegg_id, ko_id), set()))
        groups[ko_id] = genes or sorted(fallback)
    return groups


def infer_gpr(
    groups: dict[str, list[str]],
    ko_definitions: dict[str, str],
) -> tuple[str, str, str]:
    """Use OR for isoenzymes; never invent AND logic for unresolved complexes."""
    genes = sorted({gene for values in groups.values() for gene in values})
    if not genes:
        return "", "missing", "no_KO_linked_HX_gene"
    if len(groups) == 1:
        return " or ".join(genes), "complete_isoenzyme_OR", "single_KO_gene_paralogs_are_OR"
    complex_kos = [
        ko_id for ko_id in groups
        if COMPLEX_MARKER.search(ko_definitions.get(ko_id, ""))
    ]
    if complex_kos:
        return (
            "", "incomplete_complex_logic_disabled",
            "database_definitions_indicate_subunits_or_components;AND_not_inferred:"
            + ";".join(sorted(complex_kos)),
        )
    return (
        " or ".join(genes), "complete_database_alternative_OR",
        "multiple_KOs_independently_map_same_reaction_without_complex_marker",
    )


def _choose_compartment(
    genes: list[str], localization: dict[str, dict[str, str]]
) -> tuple[str, str]:
    predicted = {
        COMPARTMENT_MAP[localization[gene]["wolf_primary_compartment"]]
        for gene in genes
        if gene in localization
        and localization[gene].get("wolf_primary_compartment") in COMPARTMENT_MAP
    }
    if len(predicted) == 1:
        return next(iter(predicted)), "unanimous_available_localization_prior"
    if not predicted:
        return "c", "cytosol_default_no_localization_gate"
    return "c", "cytosol_default_conflicting_localization_requires_review"


def build_conventional_external_draft(
    *,
    audit_path: Path,
    union_model_path: Path,
    modelseed_root: Path,
    full_kegg_mapping_path: Path,
    localization_path: Path,
    kofam_ko_list_path: Path,
    rhea_reactions_path: Path,
    curated_reaction_patch_path: Path,
) -> tuple[
    object,
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, str]],
    dict[str, object],
]:
    import cobra
    from cobra import Model, Reaction

    audit_rows = read_tsv(audit_path)
    reaction_paths = sorted(modelseed_root.glob("reaction_*.tsv"))
    compound_paths = sorted(modelseed_root.glob("compound_*.tsv"))
    reaction_indexes = load_modelseed_reactions(reaction_paths)
    reaction_by_kegg = reaction_indexes["KEGG"]
    reaction_by_id = {
        row["id"]: row for path in reaction_paths for row in read_tsv(path)
    }
    compounds = load_modelseed_compounds(compound_paths)
    chebi_to_seed, kegg_to_seed = _compound_alias_indexes(compounds)
    rhea_records = load_rhea_records(rhea_reactions_path)
    chemistry, rhea_crosswalk = _chemistry_candidates(
        audit_rows, reaction_by_id, reaction_by_kegg, compounds, rhea_records,
        chebi_to_seed,
    )

    union = cobra.io.read_sbml_model(str(union_model_path))
    union_signatures, union_metabolites = union_chemistry_index(
        union, chebi_to_seed, kegg_to_seed
    )
    mapping_rows = read_tsv(full_kegg_mapping_path)
    mapping_index: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in mapping_rows:
        for reaction_id in split_values(row.get("reaction_ids", "")):
            mapping_index[(reaction_id, row["ko_id"])].add(row["gene_id"])
    localization = {row["gene_id"]: row for row in read_tsv(localization_path)}
    ko_definitions = {
        row["knum"]: row["definition"] for row in read_tsv(kofam_ko_list_path)
    }
    curated_kegg = {
        row["kegg_reaction_id"] for row in read_tsv(curated_reaction_patch_path)
    }

    patch = Model("hx308_conventional_external_draft")
    patch.name = "HX-308 conventional high-recall external Stage 1 draft layer"
    patch.compartments = {"c": "cytosol", "m": "mitochondrion", "x": "peroxisome"}
    patch.annotation["hx308.draft_policy"] = (
        "Nature_Protocol_conventional_high_recall_confidence_grading"
    )
    patch.annotation["hx308.curated_subset_is_not_admission_gate"] = "true"

    reaction_ledger: list[dict[str, object]] = []
    gpr_ledger: list[dict[str, object]] = []
    metabolite_rows: dict[str, dict[str, object]] = {}
    patch_signatures: dict[tuple[tuple[str, Fraction], ...], str] = {}

    for source in audit_rows:
        kegg_id = source["kegg_reaction_id"]
        candidate = chemistry.get(kegg_id, {})
        groups = _ko_gene_groups(source, mapping_index)
        all_genes = sorted({gene for genes in groups.values() for gene in genes})
        gpr, gpr_status, gpr_reason = infer_gpr(groups, ko_definitions)
        compartment, compartment_reason = _choose_compartment(
            all_genes, localization
        )
        curated = kegg_id in curated_kegg
        stoichiometry = candidate.get("stoichiometry", [])
        chemistry_resolved = bool(stoichiometry) and not candidate.get("failure")
        duplicate_of = ""
        identity_conflict = False
        generic: list[str] = []
        signature = ()
        if chemistry_resolved:
            signature = canonical_stoichiometry(stoichiometry)
            union_duplicates = sorted(union_signatures.get(signature, set()))
            if union_duplicates:
                duplicate_of = ";".join(union_duplicates)
            elif signature in patch_signatures:
                duplicate_of = patch_signatures[signature]
            compound_ids = sorted({compound for _, compound in stoichiometry})
            generic = _generic_compounds(compound_ids, compounds)
            for compound_id in compound_ids:
                union_candidates = union_metabolites.get((compound_id, compartment), [])
                compatible = _compatible_union_metabolites(
                    union_candidates, compounds[compound_id]
                )
                # A different protonation/formula state is not an identity
                # conflict: the explicit ModelSEED compound is retained as a
                # separate metabolite.  Only multiple equally compatible union
                # identities are ambiguous enough to disable simulation.
                if len(compatible) > 1:
                    identity_conflict = True

        simulation_active = bool(
            chemistry_resolved
            and not duplicate_of
            and not identity_conflict
            and not generic
            and gpr
            and not gpr_status.startswith("incomplete")
        )
        if duplicate_of:
            review_status = "exact_chemistry_duplicate_represented_elsewhere"
        elif not chemistry_resolved:
            review_status = "disabled_chemistry_or_crosswalk_unresolved"
        elif identity_conflict:
            review_status = "disabled_metabolite_identity_conflict"
        elif generic:
            review_status = "disabled_generic_chemistry"
        elif not gpr:
            review_status = "disabled_gpr_incomplete"
        elif candidate.get("direction_review"):
            review_status = "draft_included_direction_review_pending"
        else:
            review_status = "draft_included"
        confidence = 3 if curated else 2 if chemistry_resolved else 1
        reasons = [gpr_reason, compartment_reason]
        if candidate.get("failure"):
            reasons.append(str(candidate["failure"]))
        if identity_conflict:
            reasons.append("union_metabolite_identity_or_protonation_conflict")
        if generic:
            reasons.append("generic_compounds:" + ";".join(generic))
        if duplicate_of:
            reasons.append("exact_chemistry_duplicate_removed_from_patch")

        model_reaction_id = ""
        if chemistry_resolved and not duplicate_of:
            model_reaction_id = f"HXDRAFT_{kegg_id}_{compartment}"
            reaction = Reaction(model_reaction_id)
            reaction.name = str(candidate.get("name", kegg_id))
            if simulation_active:
                reaction.bounds = (
                    float(candidate["lower"]), float(candidate["upper"])
                )
            else:
                reaction.bounds = (0.0, 0.0)
            reaction.annotation["sbo"] = "SBO:0000176"
            reaction.annotation["kegg.reaction"] = kegg_id
            if str(candidate.get("source", "")).startswith("ModelSEED"):
                reaction.annotation["seed.reaction"] = candidate["database_ids"]
                reaction.annotation["ec-code"] = split_values(
                    candidate["reaction_record"].get("ec_numbers", "")
                )
            else:
                reaction.annotation["rhea"] = candidate["database_ids"]
                reaction.annotation["ec-code"] = split_values(
                    candidate["reaction_record"].get("ENZYME", "")
                )
            reaction.annotation["hx308.confidence_0_4"] = str(confidence)
            reaction.annotation["hx308.review_status"] = review_status
            reaction.annotation["hx308.simulation_active"] = str(simulation_active).lower()
            reaction.annotation["hx308.curated_subset"] = str(curated).lower()
            reaction.annotation["hx308.reason"] = ";".join(reasons)
            reaction.annotation["hx308.direction_policy"] = candidate["direction"]
            mapped_metabolites = {}
            for coefficient, compound_id in stoichiometry:
                compatible = _compatible_union_metabolites(
                    union_metabolites.get((compound_id, compartment), []),
                    compounds[compound_id],
                )
                if len(compatible) == 1 and not identity_conflict:
                    metabolite = compatible[0].copy()
                else:
                    metabolite = _metabolite_from_seed(
                        compound_id, compartment, compounds[compound_id]
                    )
                if metabolite.id in patch.metabolites:
                    metabolite = patch.metabolites.get_by_id(metabolite.id)
                mapped_metabolites[metabolite] = (
                    mapped_metabolites.get(metabolite, 0.0) + coefficient
                )
                compound = compounds[compound_id]
                row = metabolite_rows.setdefault(metabolite.id, {
                    "model_metabolite_id": metabolite.id,
                    "modelseed_compound_id": compound_id,
                    "compartment": compartment,
                    "name": compound["name"],
                    "formula": compound["formula"],
                    "charge": compound["charge"],
                    "kegg_compound_ids": ";".join(sorted(
                        aliases(compound.get("aliases", ""), "KEGG")
                    )),
                    "chebi_ids": ";".join(sorted(
                        f"CHEBI:{item.removeprefix('CHEBI:')}"
                        for item in aliases(compound.get("aliases", ""), "ChEBI")
                    )),
                    "inchikey": compound.get("inchikey", ""),
                    "reaction_ids": set(),
                    "simulation_active_reaction_count": 0,
                    "confidence_0_4": confidence,
                    "review_status": review_status,
                    "simulation_active": simulation_active,
                    "reason": "used_by_conventional_external_draft_reaction",
                    "source": "ModelSEEDDatabase_v1.1.2",
                })
                row["reaction_ids"].add(model_reaction_id)
                row["simulation_active_reaction_count"] += int(simulation_active)
                row["confidence_0_4"] = max(int(row["confidence_0_4"]), confidence)
                row["simulation_active"] = bool(row["simulation_active"] or simulation_active)
            reaction.add_metabolites(mapped_metabolites)
            if reaction.check_mass_balance():
                raise ValueError(
                    f"Draft reaction {model_reaction_id} failed final balance: "
                    f"{reaction.check_mass_balance()}"
                )
            if gpr:
                reaction.gene_reaction_rule = gpr
            patch.add_reactions([reaction])
            patch_signatures[signature] = model_reaction_id

        evidence_refs = (
            f"{audit_path.as_posix()}#{kegg_id};"
            f"{full_kegg_mapping_path.as_posix()}#{','.join(all_genes)}"
        )
        reaction_ledger.append({
            "kegg_reaction_id": kegg_id,
            "model_reaction_id": model_reaction_id,
            "name": candidate.get("name", ""),
            "chemistry_input_state": source["chemistry_state"],
            "chemistry_source": candidate.get("source", ""),
            "database_reaction_ids": ";".join(candidate.get("database_ids", [])),
            "ko_ids": ";".join(groups),
            "candidate_gene_ids": ";".join(all_genes),
            "proposed_gpr": gpr,
            "gpr_status": gpr_status,
            "compartment": compartment,
            "stoichiometry": serialize_stoichiometry(stoichiometry) if stoichiometry else "",
            "mass_balance_status": candidate.get("mass", source["mass_balance_status"]),
            "charge_balance_status": candidate.get("charge", source["charge_balance_status"]),
            "direction_policy": candidate.get("direction", ""),
            "lower_bound": f"{float(candidate['lower']):.12g}" if "lower" in candidate else "",
            "upper_bound": f"{float(candidate['upper']):.12g}" if "upper" in candidate else "",
            "confidence_0_4": confidence,
            "review_status": review_status,
            "simulation_active": str(simulation_active).lower(),
            "curated_subset": str(curated).lower(),
            "duplicate_of": duplicate_of,
            "reason": ";".join(reasons),
            "evidence_refs": evidence_refs,
        })
        gpr_ledger.append({
            "decision_id": f"GPR_DRAFT_EXT_{kegg_id}",
            "kegg_reaction_id": kegg_id,
            "model_reaction_id": model_reaction_id,
            "ko_ids": ";".join(groups),
            "ko_gene_groups": json.dumps(groups, sort_keys=True),
            "candidate_gene_ids": ";".join(all_genes),
            "proposed_gpr": gpr,
            "gpr_status": gpr_status,
            "confidence_0_4": confidence,
            "review_status": review_status,
            "simulation_active": str(simulation_active).lower(),
            "curated_subset": str(curated).lower(),
            "reason": gpr_reason,
            "evidence_refs": evidence_refs,
        })

    metabolite_ledger = []
    for row in sorted(metabolite_rows.values(), key=lambda item: str(item["model_metabolite_id"])):
        row = dict(row)
        row["reaction_ids"] = ";".join(sorted(row["reaction_ids"]))
        row["simulation_active"] = str(row["simulation_active"]).lower()
        metabolite_ledger.append(row)

    summary = {
        "scope": "conventional high-recall Stage 1 draft outside three reference models",
        "policy": {
            "standard_KO_EC_or_reliable_homology_mapping_enters_knowledgebase": True,
            "InterPro_and_localization_are_not_admission_gates": True,
            "same_KO_paralogs_are_OR": True,
            "complex_AND_is_never_inferred_without_explicit_logic": True,
            "curated_patch_is_subset_not_gate": True,
        },
        "input_reactions": len(audit_rows),
        "input_genes": len({
            gene for row in audit_rows for gene in split_values(row["gene_ids"])
        }),
        "chemistry_state_counts": dict(sorted(Counter(
            row["chemistry_state"] for row in audit_rows
        ).items())),
        "ledger_reactions": len(reaction_ledger),
        "sbml_patch_reactions": len(patch.reactions),
        "sbml_patch_metabolites": len(patch.metabolites),
        "sbml_patch_genes": len(patch.genes),
        "simulation_active_reactions": sum(
            row["simulation_active"] == "true" for row in reaction_ledger
        ),
        "simulation_disabled_reactions": sum(
            row["simulation_active"] == "false" for row in reaction_ledger
        ),
        "review_status_counts": dict(sorted(Counter(
            str(row["review_status"]) for row in reaction_ledger
        ).items())),
        "gpr_status_counts": dict(sorted(Counter(
            str(row["gpr_status"]) for row in gpr_ledger
        ).items())),
        "confidence_counts": dict(sorted(Counter(
            str(row["confidence_0_4"]) for row in reaction_ledger
        ).items())),
        "curated_subset_reactions": sum(
            row["curated_subset"] == "true" for row in reaction_ledger
        ),
        "exact_chemistry_duplicates_removed": sum(
            bool(row["duplicate_of"]) for row in reaction_ledger
        ),
        "rhea_crosswalk": {
            "rows": len(rhea_crosswalk),
            "resolved_balanced": sum(
                row["crosswalk_state"] == "resolved_balanced"
                for row in rhea_crosswalk
            ),
            "disabled_unresolved": sum(
                row["crosswalk_state"] != "resolved_balanced"
                for row in rhea_crosswalk
            ),
        },
        "safety": {
            "all_SBML_patch_reactions_mass_charge_balanced": all(
                not reaction.check_mass_balance() for reaction in patch.reactions
            ),
            "unresolved_chemistry_retained_in_ledger": True,
            "identity_conflicts_disabled": True,
            "gpr_incomplete_reactions_disabled": True,
            "gapfill_used": False,
        },
    }
    return (
        patch, reaction_ledger, metabolite_ledger, gpr_ledger,
        rhea_crosswalk, summary,
    )


def write_draft_bundle(
    *,
    output_directory: Path,
    patch: object,
    reaction_ledger: list[dict[str, object]],
    metabolite_ledger: list[dict[str, object]],
    gpr_ledger: list[dict[str, object]],
    rhea_crosswalk: list[dict[str, str]],
    summary: dict[str, object],
    input_paths: dict[str, Path],
) -> dict[str, object]:
    import cobra
    import libsbml

    output_directory = output_directory.resolve()
    output_directory.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(
        prefix=f".{output_directory.name}.staging-", dir=output_directory.parent
    ))
    try:
        model_path = staging / "hx308_conventional_external_draft_patch.xml"
        cobra.io.write_sbml_model(patch, str(model_path))
        document = libsbml.readSBMLFromFile(str(model_path))
        fbc = document.getModel().getPlugin("fbc")
        for index in range(fbc.getNumObjectives() - 1, -1, -1):
            fbc.removeObjective(index)
        fbc.setActiveObjectiveId("")
        if libsbml.writeSBMLToFile(document, str(model_path)) != 1:
            raise ValueError("Failed to normalize objective-free draft patch")
        qa = audit_sbml_fbc_roundtrip(model_path)
        if qa["status"] != "PASS":
            raise ValueError("Conventional external draft patch failed SBML QA")
        write_tsv(staging / "reaction_ledger.tsv", reaction_ledger, REACTION_LEDGER_FIELDS)
        write_tsv(staging / "metabolite_ledger.tsv", metabolite_ledger, METABOLITE_LEDGER_FIELDS)
        write_tsv(staging / "gpr_ledger.tsv", gpr_ledger, GPR_LEDGER_FIELDS)
        write_tsv(staging / "rhea_crosswalk.tsv", rhea_crosswalk, RHEA_CROSSWALK_FIELDS)
        qa["model_path"] = (output_directory / model_path.name).as_posix()
        write_json(qa, staging / "sbml_roundtrip.json")
        summary["output_model"] = {
            "path": (output_directory / model_path.name).as_posix(),
            "sha256": sha256_file(model_path),
            "sbml_qa": qa["status"],
        }
        write_json(summary, staging / "summary.json")
        write_json({
            "builder": "src/gsmm/model_build/conventional_external_draft.py",
            "inputs": {
                key: {"path": path.resolve().as_posix(), "sha256": sha256_file(path)}
                for key, path in input_paths.items()
            },
            "cobra_version": cobra.__version__,
        }, staging / "build_provenance.json")
        artifacts = sorted(path for path in staging.iterdir() if path.is_file())
        manifest = [{
            "artifact": path.name,
            "bytes": str(path.stat().st_size),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        } for path in artifacts]
        write_tsv(staging / "manifest.tsv", manifest, ("artifact", "bytes", "sha256"))
        if output_directory.exists():
            shutil.rmtree(output_directory)
        staging.replace(output_directory)
    finally:
        if staging.exists():
            shutil.rmtree(staging)
    return summary
