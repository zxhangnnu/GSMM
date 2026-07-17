"""Build a conservative, standalone patch of reactions outside three templates.

The patch is not gap-filling and is never merged into the core model here.
Every accepted reaction requires independently supported HX-308 gene evidence,
unambiguous database chemistry, a unique compartment, and mass/charge balance.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Iterable

from gsmm.qa.sbml import audit_sbml_fbc_roundtrip, sha256_file, write_json
from gsmm.reaction_mapping.external_chemistry import (
    balance_reaction,
    load_modelseed_compounds,
    parse_stoichiometry,
)
from gsmm.reaction_mapping.resources import load_modelseed_reactions, load_rhea_records


ADJUDICATION_FIELDS = (
    "kegg_reaction_id", "chemistry_input_state", "chemistry_source",
    "selected_database_reaction_ids", "ko_ids", "candidate_gene_ids",
    "accepted_gene_ids", "gpr", "compartment", "model_reaction_id",
    "mass_balance_status", "charge_balance_status", "direction_policy",
    "lower_bound", "upper_bound", "duplicate_union_reaction_ids",
    "generic_compound_ids", "acceptance_state", "evidence_grade",
    "integration_ready", "ec_ready", "gene_model_risk", "reason_codes",
    "evidence_refs",
)
REACTION_PATCH_FIELDS = (
    "model_reaction_id", "kegg_reaction_id", "name", "chemistry_source",
    "database_reaction_ids", "compartment", "stoichiometry", "lower_bound",
    "upper_bound", "direction_policy", "gpr", "evidence_grade",
    "integration_ready", "ec_ready", "mass_charge_balance", "evidence_refs",
)
METABOLITE_PATCH_FIELDS = (
    "model_metabolite_id", "modelseed_compound_id", "compartment", "action",
    "name", "formula", "charge", "kegg_compound_ids", "chebi_ids",
    "inchikey", "abstract_compound", "source",
)
GPR_PATCH_FIELDS = (
    "decision_id", "reaction_id", "proposed_gpr", "acceptance_state",
    "evidence_grade", "decision_source", "ec_ready", "gene_model_risk",
    "evidence_refs", "curator", "notes",
)
RHEA_CROSSWALK_FIELDS = (
    "kegg_reaction_id", "rhea_master_id", "rhea_equation",
    "chebi_ids", "modelseed_compound_ids", "crosswalk_state",
    "mass_balance_status", "charge_balance_status", "reason",
)

STRONG_KO_STATES = {"cross_source_eggnog_supported", "cross_source_supported"}
COMPARTMENT_MAP = {
    "cytosol": "c",
    "mitochondrion": "m",
    "peroxisome": "x",
}
GENERIC_NAME = re.compile(
    r"(?:^|[^a-z])(?:acceptor|donor|generic|unknown|unspecified|"
    r"protein|peptide|trna|rrna|dna|glycogen|electron-transfer flavoprotein|"
    r"acyl carrier protein)(?:[^a-z]|$)",
    re.I,
)
CHEBI_TOKEN = re.compile(r"(?:(\d+(?:\.\d+)?)\s+)?CHEBI:(\d+)")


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


def split_values(value: object, separator: str = ";") -> list[str]:
    if value is None:
        return []
    if isinstance(value, (list, tuple, set)):
        return sorted({str(item).strip() for item in value if str(item).strip()})
    return sorted({
        item.strip() for item in str(value).split(separator) if item.strip()
    })


def aliases(value: str, namespace: str) -> set[str]:
    match = re.search(
        rf"(?:^|\|){re.escape(namespace)}:\s*([^|]+)", value or "", flags=re.I
    )
    if not match:
        return set()
    output = set()
    for item in match.group(1).split(";"):
        cleaned = item.strip()
        if cleaned:
            output.add(cleaned)
    return output


def canonical_stoichiometry(
    stoichiometry: Iterable[tuple[float, str]],
) -> tuple[tuple[str, Fraction], ...]:
    """Return an orientation- and scale-independent exact signature."""
    combined: dict[str, Fraction] = defaultdict(Fraction)
    for coefficient, compound_id in stoichiometry:
        combined[compound_id] += Fraction(str(coefficient))
    combined = {key: value for key, value in combined.items() if value}
    if not combined:
        return ()
    first = combined[sorted(combined)[0]]
    scale = abs(first)
    forward = tuple(sorted((key, value / scale) for key, value in combined.items()))
    reverse = tuple((key, -value) for key, value in forward)
    return min(forward, reverse)


def serialize_stoichiometry(stoichiometry: Iterable[tuple[float, str]]) -> str:
    return ";".join(
        f"{coefficient:.12g}:{compound_id}"
        for coefficient, compound_id in sorted(
            stoichiometry, key=lambda item: (item[1], item[0])
        )
    )


def _compound_alias_indexes(
    compounds: dict[str, dict[str, str]],
) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    chebi: dict[str, set[str]] = defaultdict(set)
    kegg: dict[str, set[str]] = defaultdict(set)
    for compound_id, row in compounds.items():
        for identifier in aliases(row.get("aliases", ""), "ChEBI"):
            chebi[identifier.removeprefix("CHEBI:")].add(compound_id)
        for identifier in aliases(row.get("aliases", ""), "KEGG"):
            kegg[identifier].add(compound_id)
    return dict(chebi), dict(kegg)


def parse_rhea_equation(
    equation: str,
    chebi_to_seed: dict[str, set[str]],
) -> tuple[list[tuple[float, str]], list[str], str]:
    sides = equation.split(" = ")
    if len(sides) != 2:
        return [], [], "rhea_equation_not_master_equals_form"
    stoichiometry: list[tuple[float, str]] = []
    used_chebi: list[str] = []
    for sign, side in ((-1.0, sides[0]), (1.0, sides[1])):
        tokens = CHEBI_TOKEN.findall(side)
        if not tokens:
            return [], [], "rhea_equation_side_without_chebi"
        for coefficient, chebi_id in tokens:
            candidates = chebi_to_seed.get(chebi_id, set())
            if len(candidates) != 1:
                state = "missing" if not candidates else "ambiguous"
                return [], [], f"{state}_chebi_to_modelseed:{chebi_id}"
            stoichiometry.append(
                (sign * float(coefficient or 1), next(iter(candidates)))
            )
            used_chebi.append(chebi_id)
    return stoichiometry, used_chebi, "unique_chebi_to_modelseed_crosswalk"


def _generic_compounds(
    compound_ids: Iterable[str],
    compounds: dict[str, dict[str, str]],
) -> list[str]:
    generic = []
    for compound_id in compound_ids:
        row = compounds[compound_id]
        abstract = row.get("abstract_compound", "").lower()
        comprised = row.get("comprised_of", "").lower()
        if (
            abstract not in {"", "null", "none"}
            or comprised not in {"", "null", "none"}
            or GENERIC_NAME.search(row.get("name", ""))
        ):
            generic.append(compound_id)
    return sorted(generic)


def _bounds(reversibility: str) -> tuple[float, float, str]:
    if reversibility == "=":
        return -1000.0, 1000.0, "ModelSEED_reversibility_database_prior"
    if reversibility == ">":
        return 0.0, 1000.0, "ModelSEED_forward_database_prior"
    if reversibility == "<":
        return -1000.0, 0.0, "ModelSEED_reverse_database_prior"
    raise ValueError(f"Unsupported ModelSEED reversibility {reversibility!r}")


def _union_compound_id(
    metabolite: object,
    chebi_to_seed: dict[str, set[str]],
    kegg_to_seed: dict[str, set[str]],
) -> str | None:
    direct = split_values(metabolite.annotation.get("seed.compound"))
    if len(direct) == 1:
        return direct[0]
    candidates: set[str] = set()
    for identifier in split_values(metabolite.annotation.get("kegg.compound")):
        candidates.update(kegg_to_seed.get(identifier, set()))
    for identifier in split_values(metabolite.annotation.get("chebi")):
        candidates.update(
            chebi_to_seed.get(identifier.removeprefix("CHEBI:"), set())
        )
    return next(iter(candidates)) if len(candidates) == 1 else None


def union_chemistry_index(
    model: object,
    chebi_to_seed: dict[str, set[str]],
    kegg_to_seed: dict[str, set[str]],
) -> tuple[dict[tuple[tuple[str, Fraction], ...], set[str]], dict[tuple[str, str], list[object]]]:
    signatures: dict[tuple[tuple[str, Fraction], ...], set[str]] = defaultdict(set)
    metabolites: dict[tuple[str, str], list[object]] = defaultdict(list)
    for metabolite in model.metabolites:
        compound_id = _union_compound_id(
            metabolite, chebi_to_seed, kegg_to_seed
        )
        if compound_id:
            metabolites[(compound_id, metabolite.compartment)].append(metabolite)
    for reaction in model.reactions:
        mapped = []
        for metabolite, coefficient in reaction.metabolites.items():
            compound_id = _union_compound_id(
                metabolite, chebi_to_seed, kegg_to_seed
            )
            if not compound_id:
                mapped = []
                break
            mapped.append((coefficient, compound_id))
        if mapped:
            signatures[canonical_stoichiometry(mapped)].add(reaction.id)
    return dict(signatures), dict(metabolites)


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
    for row in audit_rows:
        kegg_id = row["kegg_reaction_id"]
        state = row["chemistry_state"]
        if state == "A_balanced_database_chemistry_candidate":
            reaction = reaction_by_id.get(row["selected_modelseed_reaction_id"])
            if not reaction:
                candidates[kegg_id] = {"failure": "selected_modelseed_record_missing"}
                continue
            stoichiometry = parse_stoichiometry(reaction["stoichiometry"])
            mass, charge, unresolved = balance_reaction(reaction, compounds)
            if unresolved or mass != "balanced" or charge != "balanced":
                candidates[kegg_id] = {"failure": "modelseed_balance_recheck_failed"}
                continue
            same_signature = [
                item for item in reaction_by_kegg.get(kegg_id, [])
                if canonical_stoichiometry(parse_stoichiometry(item["stoichiometry"]))
                == canonical_stoichiometry(stoichiometry)
            ]
            reversibilities = {
                item.get("reversibility", "") for item in same_signature
            }
            if len(reversibilities) != 1:
                candidates[kegg_id] = {
                    "failure": "conflicting_modelseed_direction_records"
                }
                continue
            try:
                lower, upper, direction = _bounds(reaction["reversibility"])
            except ValueError:
                candidates[kegg_id] = {
                    "failure": "unresolved_modelseed_direction"
                }
                continue
            candidates[kegg_id] = {
                "source": "ModelSEED_v1.1.2_KEGG_exact_alias",
                "database_ids": [reaction["id"]],
                "name": reaction.get("name", "") or kegg_id,
                "stoichiometry": stoichiometry,
                "mass": mass,
                "charge": charge,
                "lower": lower,
                "upper": upper,
                "direction": direction,
                "integration_ready": True,
                "reaction_record": reaction,
            }
        elif state == "B_Rhea_curated_requires_compound_crosswalk":
            resolved = []
            for rhea_id in split_values(row["rhea_master_ids"]):
                record = rhea_records.get(rhea_id, {})
                equation = record.get("EQUATION", "")
                stoichiometry, chebi_ids, reason = parse_rhea_equation(
                    equation, chebi_to_seed
                )
                if stoichiometry:
                    synthetic = {
                        "stoichiometry": ";".join(
                            f"{coefficient}:{compound_id}:0:"
                            for coefficient, compound_id in stoichiometry
                        )
                    }
                    mass, charge, unresolved = balance_reaction(
                        synthetic, compounds
                    )
                    if unresolved:
                        reason = "crosswalk_compound_formula_or_charge_unresolved"
                    elif mass != "balanced" or charge != "balanced":
                        reason = "rhea_crosswalk_mass_or_charge_unbalanced"
                    else:
                        resolved.append((rhea_id, record, stoichiometry))
                else:
                    mass, charge = "unresolved", "unresolved"
                crosswalk_rows.append({
                    "kegg_reaction_id": kegg_id,
                    "rhea_master_id": rhea_id,
                    "rhea_equation": equation,
                    "chebi_ids": ";".join(chebi_ids),
                    "modelseed_compound_ids": ";".join(
                        sorted({compound for _, compound in stoichiometry})
                    ),
                    "crosswalk_state": (
                        "resolved_balanced"
                        if stoichiometry and mass == "balanced"
                        and charge == "balanced"
                        else "unresolved_C"
                    ),
                    "mass_balance_status": mass,
                    "charge_balance_status": charge,
                    "reason": reason,
                })
            signatures = {
                canonical_stoichiometry(item[2]) for item in resolved
            }
            if not resolved:
                candidates[kegg_id] = {
                    "failure": "rhea_chebi_crosswalk_not_unique_balanced"
                }
            elif len(signatures) != 1:
                candidates[kegg_id] = {
                    "failure": "multiple_rhea_masters_nonidentical_chemistry"
                }
            else:
                rhea_ids = sorted(item[0] for item in resolved)
                record = resolved[0][1]
                candidates[kegg_id] = {
                    "source": "Rhea_141_master_ChEBI_to_ModelSEED_unique_crosswalk",
                    "database_ids": rhea_ids,
                    "name": record.get("DEFINITION", "") or kegg_id,
                    "stoichiometry": resolved[0][2],
                    "mass": "balanced",
                    "charge": "balanced",
                    "lower": -1000.0,
                    "upper": 1000.0,
                    "direction": (
                        "Rhea_master_is_direction_neutral;"
                        "physiological_direction_pending"
                    ),
                    "integration_ready": False,
                    "reaction_record": record,
                }
        else:
            candidates[kegg_id] = {"failure": "chemistry_unresolved_C"}
    return candidates, crosswalk_rows


def _risk_index(path: Path | None) -> dict[str, str]:
    if path is None or not path.exists():
        return {}
    return {
        row["gene_id"]: row["classification"]
        for row in read_tsv(path)
        if row.get("gene_id")
    }


def _protein_risk(
    gene_ids: list[str],
    swissprot: dict[str, dict[str, str]],
    targeted_risk: dict[str, str],
) -> tuple[str, bool]:
    risks = []
    for gene_id in gene_ids:
        targeted = targeted_risk.get(gene_id, "")
        if targeted and targeted != "confirmed_complete":
            risks.append(f"{gene_id}:{targeted}")
        elif swissprot.get(gene_id, {}).get("evidence_class") == (
            "partial_fragment_or_fusion_candidate"
        ):
            risks.append(f"{gene_id}:partial_fragment_or_fusion_candidate")
    return ";".join(risks) or "none_identified", not risks


def _new_metabolite_id(compound_id: str, compartment: str) -> str:
    return f"ms_{compound_id}[{compartment}]"


def _compatible_union_metabolites(
    candidates: list[object],
    compound: dict[str, str],
) -> list[object]:
    """Require the union metabolite to use the same protonation/formula state."""
    try:
        expected_charge = int(float(compound["charge"]))
    except (TypeError, ValueError):
        return []
    return [
        metabolite
        for metabolite in candidates
        if metabolite.formula == compound["formula"]
        and metabolite.charge == expected_charge
    ]


def _metabolite_from_seed(
    compound_id: str,
    compartment: str,
    compound: dict[str, str],
) -> object:
    from cobra import Metabolite

    metabolite = Metabolite(
        _new_metabolite_id(compound_id, compartment),
        name=compound["name"],
        formula=compound["formula"],
        charge=int(float(compound["charge"])),
        compartment=compartment,
    )
    metabolite.annotation["sbo"] = "SBO:0000247"
    metabolite.annotation["seed.compound"] = compound_id
    kegg = sorted(aliases(compound.get("aliases", ""), "KEGG"))
    chebi = sorted(
        f"CHEBI:{item.removeprefix('CHEBI:')}"
        for item in aliases(compound.get("aliases", ""), "ChEBI")
    )
    if kegg:
        metabolite.annotation["kegg.compound"] = kegg
    if chebi:
        metabolite.annotation["chebi"] = chebi
    if compound.get("inchikey") not in {"", "null"}:
        metabolite.annotation["inchikey"] = compound["inchikey"]
    metabolite.annotation["hx308.patch_source"] = "ModelSEEDDatabase_v1.1.2"
    return metabolite


def build_external_chemistry_patch(
    *,
    audit_path: Path,
    union_model_path: Path,
    modelseed_root: Path,
    full_ko_evidence_path: Path,
    full_kegg_mapping_path: Path,
    interpro_evidence_path: Path,
    localization_path: Path,
    lipid_priority_path: Path,
    swissprot_path: Path,
    targeted_gene_model_audit_path: Path | None,
    rhea_reactions_path: Path,
) -> tuple[object, list[dict[str, object]], list[dict[str, object]], list[dict[str, object]], list[dict[str, object]], list[dict[str, str]], dict[str, object]]:
    """Build the standalone patch and complete candidate audit."""
    import cobra
    from cobra import Model, Reaction

    audit_rows = read_tsv(audit_path)
    reaction_paths = sorted(modelseed_root.glob("reaction_*.tsv"))
    compound_paths = sorted(modelseed_root.glob("compound_*.tsv"))
    reaction_indexes = load_modelseed_reactions(reaction_paths)
    reaction_by_kegg = reaction_indexes["KEGG"]
    reaction_by_id = {
        row["id"]: row
        for path in reaction_paths
        for row in read_tsv(path)
    }
    compounds = load_modelseed_compounds(compound_paths)
    chebi_to_seed, kegg_to_seed = _compound_alias_indexes(compounds)
    rhea_records = load_rhea_records(rhea_reactions_path)
    chemistry, rhea_crosswalk = _chemistry_candidates(
        audit_rows,
        reaction_by_id,
        reaction_by_kegg,
        compounds,
        rhea_records,
        chebi_to_seed,
    )

    union = cobra.io.read_sbml_model(str(union_model_path))
    union_signatures, union_metabolites = union_chemistry_index(
        union, chebi_to_seed, kegg_to_seed
    )
    ko_evidence = {
        (row["gene_id"], row["ko_id"]): row
        for row in read_tsv(full_ko_evidence_path)
    }
    interpro = {
        row["gene_id"]: row for row in read_tsv(interpro_evidence_path)
    }
    localization = {
        row["gene_id"]: row for row in read_tsv(localization_path)
    }
    swissprot = {
        row["gene_id"]: row for row in read_tsv(swissprot_path)
    }
    lipid_genes = {
        row["gene_id"] for row in read_tsv(lipid_priority_path)
    }
    targeted_risk = _risk_index(targeted_gene_model_audit_path)

    ko_breadth: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(full_kegg_mapping_path):
        for reaction_id in split_values(row.get("reaction_ids", "")):
            ko_breadth[row["ko_id"]].add(reaction_id)

    patch = Model("hx308_external_three_model_chemistry_patch")
    patch.name = (
        "HX-308 evidence-gated chemistry patch outside iVS1191+iCS1079+iCY1170"
    )
    patch.compartments = {
        "c": "cytosol", "m": "mitochondrion", "x": "peroxisome"
    }
    patch.annotation["hx308.patch_scope"] = (
        "standalone_not_gapfill_not_merged_into_core_or_lipid"
    )
    patch.annotation["hx308.union_model_sha256"] = sha256_file(union_model_path)
    accepted_signatures: set[tuple[tuple[str, Fraction], ...]] = set()
    adjudication: list[dict[str, object]] = []
    reaction_patch: list[dict[str, object]] = []
    metabolite_rows: dict[str, dict[str, object]] = {}
    gpr_patch: list[dict[str, object]] = []

    for source_row in audit_rows:
        kegg_id = source_row["kegg_reaction_id"]
        candidate = chemistry.get(kegg_id, {})
        reasons: list[str] = []
        chemistry_source = str(candidate.get("source", ""))
        stoichiometry = candidate.get("stoichiometry", [])
        kos = split_values(source_row["ko_ids"])
        all_genes = split_values(source_row["gene_ids"])
        if candidate.get("failure"):
            reasons.append(str(candidate["failure"]))
        if len(kos) != 1:
            reasons.append("multiple_KOs_complex_or_subunit_logic_unresolved")
        if any(gene_id in lipid_genes for gene_id in all_genes):
            reasons.append("lipid_priority_scope_excluded_from_external_patch")
        if len(kos) == 1 and len(ko_breadth[kos[0]]) != 1:
            reasons.append(
                "KO_maps_multiple_global_KEGG_substrate_reactions_without_specificity_evidence"
            )

        accepted_genes = []
        gene_failure_counts: Counter[str] = Counter()
        for gene_id in all_genes:
            if len(kos) != 1:
                continue
            evidence = ko_evidence.get((gene_id, kos[0]), {})
            ip = interpro.get(gene_id, {})
            loc = localization.get(gene_id, {})
            failures = []
            if evidence.get("evidence_status") not in STRONG_KO_STATES:
                failures.append("KO_not_cross_source_supported")
            if evidence.get("disjoint_conflict") != "false":
                failures.append("KO_disjoint_conflict")
            if evidence.get("excluded_from_metabolic_gpr") != "false":
                failures.append("excluded_from_metabolic_gpr")
            if ip.get("interpro_catalytic_candidate") != "true":
                failures.append("no_InterPro_catalytic_support")
            if loc.get("wolf_primary_compartment") not in COMPARTMENT_MAP:
                failures.append("localization_not_single_supported_compartment")
            if loc.get("tmbed_signal_peptide") != "false":
                failures.append("signal_peptide_conflicts_internal_reaction")
            if loc.get("tmbed_multipass") != "false":
                failures.append("multipass_conflicts_nontransport_chemistry")
            if failures:
                gene_failure_counts.update(failures)
            else:
                accepted_genes.append(gene_id)
        if not accepted_genes:
            reasons.append("no_gene_passes_KO_InterPro_localization_topology_gate")
        if any(
            re.search(
                r"\bsubunit\b",
                interpro[gene_id].get("catalytic_descriptions", ""),
                flags=re.I,
            )
            for gene_id in accepted_genes
        ):
            reasons.append(
                "InterPro_indicates_complex_subunit_but_complete_GPR_logic_unknown"
            )
        compartments = {
            COMPARTMENT_MAP[localization[gene_id]["wolf_primary_compartment"]]
            for gene_id in accepted_genes
        }
        if len(compartments) > 1:
            reasons.append("accepted_gene_localization_compartment_conflict")
        compartment = next(iter(compartments)) if len(compartments) == 1 else ""

        duplicate_ids: list[str] = []
        generic: list[str] = []
        signature = ()
        if stoichiometry:
            signature = canonical_stoichiometry(stoichiometry)
            duplicate_ids = sorted(union_signatures.get(signature, set()))
            if duplicate_ids:
                reasons.append("exact_chemistry_duplicate_of_three_model_union")
            if signature in accepted_signatures:
                reasons.append("duplicate_of_earlier_external_patch_reaction")
            compound_ids = sorted({compound for _, compound in stoichiometry})
            generic = _generic_compounds(compound_ids, compounds)
            if generic:
                reasons.append("generic_or_abstract_compound")
            if compartment:
                ambiguous_metabolites = [
                    compound_id
                    for compound_id in compound_ids
                    if len(_compatible_union_metabolites(
                        union_metabolites.get((compound_id, compartment), []),
                        compounds[compound_id],
                    )) > 1
                ]
                if ambiguous_metabolites:
                    reasons.append("ambiguous_union_metabolite_crosswalk")
        if candidate.get("reaction_record", {}).get("is_transport") == "1":
            reasons.append("transport_reaction_outside_internal_patch_scope")

        risk, ec_ready = _protein_risk(
            sorted(accepted_genes), swissprot, targeted_risk
        )
        accepted = not reasons
        reaction_id = f"HXEXT_{kegg_id}_{compartment}" if accepted else ""
        gpr = " or ".join(sorted(accepted_genes)) if accepted else ""
        grade = (
            "A_curated_chemistry_B_supported_GPR"
            if accepted and chemistry_source.startswith("ModelSEED")
            else "B_supported_patch_only"
            if accepted
            else "C_rejected_or_unresolved"
        )
        integration_ready = bool(candidate.get("integration_ready", False))
        if accepted:
            reaction = Reaction(reaction_id)
            reaction.name = str(candidate["name"])
            reaction.bounds = (
                float(candidate["lower"]), float(candidate["upper"])
            )
            reaction.annotation["sbo"] = "SBO:0000176"
            reaction.annotation["kegg.reaction"] = kegg_id
            if chemistry_source.startswith("ModelSEED"):
                reaction.annotation["seed.reaction"] = candidate["database_ids"]
                reaction.annotation["ec-code"] = split_values(
                    candidate["reaction_record"].get("ec_numbers", "")
                )
            else:
                reaction.annotation["rhea"] = candidate["database_ids"]
                reaction.annotation["ec-code"] = split_values(
                    candidate["reaction_record"].get("ENZYME", "")
                )
            reaction.annotation["hx308.patch_chemistry_source"] = chemistry_source
            reaction.annotation["hx308.patch_evidence_grade"] = grade
            reaction.annotation["hx308.patch_integration_ready"] = str(
                integration_ready
            ).lower()
            reaction.annotation["hx308.patch_ec_ready"] = str(ec_ready).lower()
            reaction.annotation["hx308.patch_direction_policy"] = candidate[
                "direction"
            ]
            metabolites_for_reaction = {}
            for coefficient, compound_id in stoichiometry:
                existing = _compatible_union_metabolites(
                    union_metabolites.get((compound_id, compartment), []),
                    compounds[compound_id],
                )
                if len(existing) == 1:
                    metabolite = existing[0].copy()
                    action = "reuse_three_model_union_metabolite_identity"
                else:
                    metabolite = _metabolite_from_seed(
                        compound_id, compartment, compounds[compound_id]
                    )
                    action = "add_ModelSEED_v1.1.2_metabolite"
                if metabolite.id in patch.metabolites:
                    metabolite = patch.metabolites.get_by_id(metabolite.id)
                metabolites_for_reaction[metabolite] = (
                    metabolites_for_reaction.get(metabolite, 0.0) + coefficient
                )
                if metabolite.id not in metabolite_rows:
                    compound = compounds[compound_id]
                    metabolite_rows[metabolite.id] = {
                        "model_metabolite_id": metabolite.id,
                        "modelseed_compound_id": compound_id,
                        "compartment": compartment,
                        "action": action,
                        "name": compound["name"],
                        "formula": compound["formula"],
                        "charge": compound["charge"],
                        "kegg_compound_ids": ";".join(
                            sorted(aliases(compound.get("aliases", ""), "KEGG"))
                        ),
                        "chebi_ids": ";".join(sorted(
                            f"CHEBI:{item.removeprefix('CHEBI:')}"
                            for item in aliases(
                                compound.get("aliases", ""), "ChEBI"
                            )
                        )),
                        "inchikey": compound.get("inchikey", ""),
                        "abstract_compound": compound.get(
                            "abstract_compound", ""
                        ),
                        "source": "ModelSEEDDatabase_v1.1.2",
                    }
            reaction.add_metabolites(metabolites_for_reaction)
            reaction.gene_reaction_rule = gpr
            imbalance = reaction.check_mass_balance()
            if imbalance:
                raise ValueError(
                    f"Accepted patch reaction {reaction_id} failed final balance: "
                    f"{imbalance}"
                )
            patch.add_reactions([reaction])
            accepted_signatures.add(signature)
            evidence_refs = (
                f"{audit_path.as_posix()}#{kegg_id};"
                f"{full_ko_evidence_path.as_posix()}#"
                + ",".join(accepted_genes)
                + f";{full_kegg_mapping_path.as_posix()}#"
                + ",".join(accepted_genes)
                + f";{interpro_evidence_path.as_posix()}#"
                + ",".join(accepted_genes)
                + f";{localization_path.as_posix()}#"
                + ",".join(accepted_genes)
                + f";{swissprot_path.as_posix()}#"
                + ",".join(accepted_genes)
            )
            reaction_patch.append({
                "model_reaction_id": reaction_id,
                "kegg_reaction_id": kegg_id,
                "name": candidate["name"],
                "chemistry_source": chemistry_source,
                "database_reaction_ids": ";".join(candidate["database_ids"]),
                "compartment": compartment,
                "stoichiometry": serialize_stoichiometry(stoichiometry),
                "lower_bound": f"{candidate['lower']:.12g}",
                "upper_bound": f"{candidate['upper']:.12g}",
                "direction_policy": candidate["direction"],
                "gpr": gpr,
                "evidence_grade": grade,
                "integration_ready": str(integration_ready).lower(),
                "ec_ready": str(ec_ready).lower(),
                "mass_charge_balance": "balanced",
                "evidence_refs": evidence_refs,
            })
            gpr_patch.append({
                "decision_id": f"GPR_EXT_{kegg_id}_{compartment}",
                "reaction_id": reaction_id,
                "proposed_gpr": gpr,
                "acceptance_state": "accepted_patch_only",
                "evidence_grade": grade,
                "decision_source": (
                    "external_three_model_chemistry_single_KO_cross_source_"
                    "InterPro_localization_gate"
                ),
                "ec_ready": str(ec_ready).lower(),
                "gene_model_risk": risk,
                "evidence_refs": evidence_refs,
                "curator": "Codex_external_patch_pending_owner_review",
                "notes": (
                    "Standalone patch only; not gap-filled and not merged into "
                    "core/lipid. Physiological direction pending for Rhea-only "
                    "chemistry."
                ),
            })
        else:
            evidence_refs = f"{audit_path.as_posix()}#{kegg_id}"
        adjudication.append({
            "kegg_reaction_id": kegg_id,
            "chemistry_input_state": source_row["chemistry_state"],
            "chemistry_source": chemistry_source,
            "selected_database_reaction_ids": ";".join(
                candidate.get("database_ids", [])
            ),
            "ko_ids": ";".join(kos),
            "candidate_gene_ids": ";".join(all_genes),
            "accepted_gene_ids": ";".join(sorted(accepted_genes)),
            "gpr": gpr,
            "compartment": compartment,
            "model_reaction_id": reaction_id,
            "mass_balance_status": candidate.get("mass", "unresolved"),
            "charge_balance_status": candidate.get("charge", "unresolved"),
            "direction_policy": candidate.get("direction", ""),
            "lower_bound": (
                f"{candidate['lower']:.12g}" if "lower" in candidate else ""
            ),
            "upper_bound": (
                f"{candidate['upper']:.12g}" if "upper" in candidate else ""
            ),
            "duplicate_union_reaction_ids": ";".join(duplicate_ids),
            "generic_compound_ids": ";".join(generic),
            "acceptance_state": (
                "accepted_patch_only" if accepted else "rejected_or_unresolved"
            ),
            "evidence_grade": grade,
            "integration_ready": str(integration_ready and accepted).lower(),
            "ec_ready": str(ec_ready and accepted).lower(),
            "gene_model_risk": risk,
            "reason_codes": (
                "accepted_all_gates"
                if accepted
                else ";".join(sorted(set(reasons)))
            ),
            "evidence_refs": evidence_refs,
        })

    summary = {
        "scope": (
            "standalone evidence patch outside iVS1191+iCS1079+iCY1170; "
            "not gapfill; not merged into core or lipid"
        ),
        "input_candidates": len(audit_rows),
        "input_chemistry_states": dict(sorted(Counter(
            row["chemistry_state"] for row in audit_rows
        ).items())),
        "accepted_patch_reactions": len(reaction_patch),
        "accepted_patch_genes": len({
            gene.id for reaction in patch.reactions for gene in reaction.genes
        }),
        "accepted_patch_metabolites": len(patch.metabolites),
        "accepted_by_chemistry_source": dict(sorted(Counter(
            row["chemistry_source"] for row in reaction_patch
        ).items())),
        "integration_ready_reactions": sum(
            row["integration_ready"] == "true" for row in reaction_patch
        ),
        "patch_only_direction_pending_reactions": sum(
            row["integration_ready"] == "false" for row in reaction_patch
        ),
        "ec_ready_reactions": sum(
            row["ec_ready"] == "true" for row in reaction_patch
        ),
        "ec_not_ready_reactions": sum(
            row["ec_ready"] == "false" for row in reaction_patch
        ),
        "rhea_crosswalk": {
            "rows": len(rhea_crosswalk),
            "resolved_balanced": sum(
                row["crosswalk_state"] == "resolved_balanced"
                for row in rhea_crosswalk
            ),
            "unresolved_C": sum(
                row["crosswalk_state"] == "unresolved_C"
                for row in rhea_crosswalk
            ),
        },
        "top_rejection_reasons": dict(Counter(
            reason
            for row in adjudication
            if row["acceptance_state"] != "accepted_patch_only"
            for reason in split_values(row["reason_codes"])
        ).most_common(20)),
        "safety": {
            "union_model_mutated": False,
            "gapfill_used": False,
            "core_or_lipid_decisions_modified": False,
            "all_patch_reactions_mass_charge_balanced": all(
                not reaction.check_mass_balance() for reaction in patch.reactions
            ),
            "partial_or_fusion_can_enter_GSMM_but_ec_ready_false": True,
        },
    }
    return (
        patch, adjudication, reaction_patch,
        list(metabolite_rows.values()), gpr_patch,
        rhea_crosswalk, summary,
    )


def write_patch_bundle(
    *,
    output_directory: Path,
    patch: object,
    adjudication: list[dict[str, object]],
    reaction_patch: list[dict[str, object]],
    metabolite_patch: list[dict[str, object]],
    gpr_patch: list[dict[str, object]],
    rhea_crosswalk: list[dict[str, str]],
    summary: dict[str, object],
    input_paths: dict[str, Path],
) -> dict[str, object]:
    import cobra

    output_directory = output_directory.resolve()
    output_directory.parent.mkdir(parents=True, exist_ok=True)
    if output_directory.exists():
        raise FileExistsError(
            f"Refusing to overwrite published patch directory: {output_directory}"
        )
    staging = Path(tempfile.mkdtemp(
        prefix=f".{output_directory.name}.staging-",
        dir=output_directory.parent,
    ))
    try:
        model_path = staging / "hx308_external_chemistry_patch.xml"
        cobra.io.write_sbml_model(patch, str(model_path))
        # COBRApy emits an empty FBC objective for objective-free models. A
        # standalone reaction patch intentionally has no optimization objective.
        import libsbml

        document = libsbml.readSBMLFromFile(str(model_path))
        fbc = document.getModel().getPlugin("fbc")
        for index in range(fbc.getNumObjectives() - 1, -1, -1):
            fbc.removeObjective(index)
        fbc.setActiveObjectiveId("")
        if libsbml.writeSBMLToFile(document, str(model_path)) != 1:
            raise ValueError("Failed to remove empty objective from patch SBML")
        qa = audit_sbml_fbc_roundtrip(model_path)
        if qa["status"] != "PASS":
            raise ValueError("Standalone external chemistry patch failed SBML QA")
        durable_model_path = output_directory / model_path.name
        qa["model_path"] = durable_model_path.as_posix()
        qa_path = staging / "sbml_roundtrip.json"
        write_json(qa, qa_path)
        paths = {
            "candidate_adjudication.tsv": (
                adjudication, ADJUDICATION_FIELDS
            ),
            "reaction_patch.tsv": (reaction_patch, REACTION_PATCH_FIELDS),
            "metabolite_patch.tsv": (
                metabolite_patch, METABOLITE_PATCH_FIELDS
            ),
            "gpr_decisions.tsv": (gpr_patch, GPR_PATCH_FIELDS),
            "rhea_compound_crosswalk.tsv": (
                rhea_crosswalk, RHEA_CROSSWALK_FIELDS
            ),
        }
        for filename, (rows, fields) in paths.items():
            write_tsv(staging / filename, rows, fields)
        summary["output_model"] = {
            "path": durable_model_path.as_posix(),
            "sha256": sha256_file(model_path),
            "sbml_qa": qa["status"],
        }
        summary_path = staging / "summary.json"
        write_json(summary, summary_path)
        provenance_path = staging / "build_provenance.json"
        write_json({
            "builder": "src/gsmm/model_build/external_chemistry_patch.py",
            "publication_policy": (
                "complete validated staging directory atomically renamed"
            ),
            "inputs": {
                key: {
                    "path": path.resolve().as_posix(),
                    "sha256": sha256_file(path),
                }
                for key, path in input_paths.items()
            },
            "cobra_version": cobra.__version__,
        }, provenance_path)
        artifacts = sorted(path for path in staging.iterdir() if path.is_file())
        manifest = [{
            "artifact": path.name,
            "bytes": str(path.stat().st_size),
            "sha256": sha256_file(path),
        } for path in artifacts]
        manifest_path = staging / "manifest.tsv"
        write_tsv(
            manifest_path, manifest, ("artifact", "bytes", "sha256")
        )
        # Verify the exact bytes described by the manifest before publication.
        for row in read_tsv(manifest_path):
            artifact = staging / row["artifact"]
            if (
                artifact.stat().st_size != int(row["bytes"])
                or sha256_file(artifact) != row["sha256"]
            ):
                raise ValueError(
                    f"Pre-publication manifest verification failed: {artifact}"
                )
        staging.replace(output_directory)
    finally:
        if staging.exists():
            shutil.rmtree(staging)
    return summary


def write_patch_report(
    *,
    report_directory: Path,
    output_directory: Path,
    summary: dict[str, object],
    reaction_patch: list[dict[str, object]],
) -> Path:
    """Write a concise scientific interpretation of the published bundle."""
    report_directory.mkdir(parents=True, exist_ok=True)
    path = report_directory / "README.md"
    table = "\n".join(
        "| {kegg} | {reaction} | {gpr} | {source} | {compartment} | {integration} | {ec} |".format(
            kegg=row["kegg_reaction_id"],
            reaction=row["model_reaction_id"],
            gpr=row["gpr"],
            source=row["chemistry_source"],
            compartment=row["compartment"],
            integration=row["integration_ready"],
            ec=row["ec_ready"],
        )
        for row in reaction_patch
    )
    sources = summary["accepted_by_chemistry_source"]
    rhea = summary["rhea_crosswalk"]
    path.write_text(
        "# HX-308 three-model-external chemistry patch\n\n"
        "> Standalone evidence patch only: no gap-filling and no merge into "
        "the high-confidence core or lipid model. Owner review is required "
        "before integration.\n\n"
        "## Outcome\n\n"
        f"- Outside-template KEGG inputs: {summary['input_candidates']:,}.\n"
        f"- Accepted patch reactions: {summary['accepted_patch_reactions']:,}; "
        f"genes: {summary['accepted_patch_genes']:,}; metabolites: "
        f"{summary['accepted_patch_metabolites']:,}.\n"
        f"- ModelSEED exact-chemistry acceptances: "
        f"{sources.get('ModelSEED_v1.1.2_KEGG_exact_alias', 0):,}; "
        f"Rhea/ChEBI crosswalk acceptances: "
        f"{sources.get('Rhea_141_master_ChEBI_to_ModelSEED_unique_crosswalk', 0):,}.\n"
        f"- ec-ready: {summary['ec_ready_reactions']:,}; ec-not-ready due "
        f"partial/fusion risk: {summary['ec_not_ready_reactions']:,}.\n"
        f"- SBML Level 3 FBC round-trip: "
        f"{summary['output_model']['sbml_qa']}.\n\n"
        "## Accepted patch\n\n"
        "| KEGG | Patch reaction | GPR | Chemistry | Compartment | "
        "Direction ready | ec-ready |\n"
        "| --- | --- | --- | --- | --- | --- | --- |\n"
        f"{table}\n\n"
        "## Scientific gates\n\n"
        "Acceptance required balanced non-generic chemistry, no exact union "
        "duplicate, one KO, one global KEGG reaction for that KO, cross-source "
        "KO support, InterPro catalytic support, no KO/topology conflict and "
        "one supported compartment. InterPro subunits without a complete "
        "complex GPR were rejected. No connectivity or growth objective was "
        "used.\n\n"
        "## Rhea-only resolution\n\n"
        f"Among {rhea['rows']:,} Rhea master rows, "
        f"{rhea['resolved_balanced']:,} had unique ChEBI-to-ModelSEED "
        f"crosswalks and passed rebalancing; {rhea['unresolved_C']:,} remained "
        "C. Rhea master equations are treated as direction-neutral, so their "
        "physiological directions remain pending.\n\n"
        "## Published directory\n\n"
        f"{output_directory.as_posix()}\n\n"
        "The directory contains candidate adjudication, Rhea crosswalk, "
        "reaction/metabolite/GPR patch tables, standalone SBML, QA, provenance "
        "and a verified manifest. ModelSEED v1.1.2 and Rhea release 141 source "
        "hashes are frozen in build_provenance.json.\n",
        encoding="utf-8",
    )
    return path
