"""Evidence-gated union of three Schizochytrium reference reconstructions.

The iVS1191-derived HX core remains untouched.  Reactions unique to iCS1079
or iCY1170_DHA are admitted only when their chemistry is parseable and balanced
and a complete reference Boolean rule can be mapped to independently supported
HX leaves.  Every one of the 3,487 crosswalk clusters receives an adjudication
record, including rejected and unresolved clusters.
"""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from gsmm.gpr.multimodel import normalize_metabolite_id, normalize_reaction_id


@dataclass(frozen=True)
class SourceReaction:
    model_id: str
    reaction_id: str
    reaction: Any | None
    parse_status: str
    parse_note: str


@dataclass(frozen=True)
class MappedRule:
    model_id: str
    reaction_id: str
    template_rule: str
    mapped_rule: str
    status: str
    grade: str
    leaf_count: int
    mapped_leaf_count: int
    evidence: str
    note: str


CLUSTER_FIELDS = (
    "reaction_cluster_id", "cluster_models", "members", "crosswalk_bases",
    "representative_model", "representative_reaction_id", "representative_policy",
    "chemistry_status", "chemistry_note", "mass_charge_status", "duplicate_status",
    "gpr_status", "gpr_grade", "mapped_gpr", "union_reaction_id", "model_action",
    "source_metabolites_added", "lipid_categories", "notes",
)

GPR_FIELDS = (
    "decision_id", "reaction_cluster_id", "union_reaction_id", "representative_model",
    "representative_reaction_id", "template_models_considered", "template_rules",
    "mapped_rules", "final_gpr", "evidence_grade", "decision_state", "logic_class",
    "accepted_gene_ids", "evidence_refs", "conflict_note", "curator",
)

ENZYME_FIELDS = (
    "gene_id", "protein_length_aa", "molecular_weight_da", "ko_ids", "ec_numbers",
    "predicted_compartment", "reaction_ids", "reaction_count", "gpr_roles",
    "complex_stoichiometry_known", "gene_model_risk", "evidence_grade",
    "evidence_sources", "enzyme_constraint_ready", "constraint_blocker",
)

MODEL_GPR_COVERAGE_FIELDS = (
    "reaction_id", "reaction_name", "gpr", "gene_count", "evidence_grade",
    "source_model", "source_reaction_id", "reaction_cluster_id", "confidence_score",
    "review_status", "simulation_active", "candidate_gene_ids", "coverage_state",
)

FULL_DRAFT_LEDGER_FIELDS = (
    "entry_id", "source_scope", "reaction_cluster_id", "model_reaction_id",
    "source_model", "source_reaction_id", "confidence_score", "evidence_basis",
    "review_status", "simulation_active", "chemistry_status", "gpr_status",
    "proposed_gpr", "final_gpr", "candidate_gene_ids", "notes",
)

EXTERNAL_KEGG_FIELDS = (
    "kegg_reaction_id", "selected_modelseed_reaction_id", "ko_ids", "candidate_gene_ids",
    "accepted_gene_ids", "chemistry_state", "chemistry_status", "gpr_status",
    "union_reaction_id", "model_action", "mapped_compounds", "new_metabolites",
    "mass_charge_status", "evidence_grade", "notes",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields: Iterable[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fields), delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _notes_value(notes: str, key: str) -> str:
    match = re.search(rf"{re.escape(key)}\s*:\s*([^<\n]+)", notes, flags=re.IGNORECASE)
    return match.group(1).strip() if match else ""


def load_icy_traceable(path: Path) -> tuple[dict[str, SourceReaction], dict[str, Any]]:
    """Read the author-distributed valid L3 file without silently repairing blank species.

    COBRApy decodes the three blank species into duplicate identifiers.  Here
    they remain explicit invalid source nodes; every reaction referencing one
    is rejected with provenance instead of receiving an invented metabolite.
    """
    import libsbml
    from cobra import Metabolite, Reaction

    document = libsbml.readSBMLFromFile(str(path))
    model = document.getModel()
    parameters = {item.getId(): float(item.getValue()) for item in model.getListOfParameters()}
    metabolites: dict[str, Any | None] = {}
    invalid_species: list[str] = []
    for index, species in enumerate(model.getListOfSpecies()):
        raw_id = species.getId()
        base, parsed_compartment = normalize_metabolite_id(raw_id)
        compartment = species.getCompartment() or parsed_compartment
        if not base:
            invalid_species.append(f"index={index};raw_id={raw_id};name={species.getName()}")
            metabolites[raw_id] = None
            continue
        identifier = f"{base}[{compartment}]" if compartment else base
        plugin = species.getPlugin("fbc")
        formula = plugin.getChemicalFormula() if plugin is not None and plugin.isSetChemicalFormula() else ""
        charge: int | None = plugin.getCharge() if plugin is not None and plugin.isSetCharge() else None
        notes = species.getNotesString()
        formula = formula or _notes_value(notes, "FORMULA")
        if charge is None:
            raw_charge = _notes_value(notes, "CHARGE")
            try:
                charge = int(float(raw_charge)) if raw_charge else None
            except ValueError:
                charge = None
        metabolite = Metabolite(identifier, name=species.getName(), compartment=compartment)
        metabolite.formula = formula or None
        metabolite.charge = charge
        metabolite.annotation["hx308.source_species_id"] = raw_id
        metabolites[raw_id] = metabolite

    templates: dict[str, SourceReaction] = {}
    invalid_reaction_refs = 0
    for source in model.getListOfReactions():
        reaction_id = normalize_reaction_id(source.getId())
        invalid_refs = []
        stoichiometry: dict[Any, float] = defaultdict(float)
        for ref in source.getListOfReactants():
            metabolite = metabolites.get(ref.getSpecies())
            if metabolite is None:
                invalid_refs.append(ref.getSpecies())
            else:
                stoichiometry[metabolite] -= float(ref.getStoichiometry())
        for ref in source.getListOfProducts():
            metabolite = metabolites.get(ref.getSpecies())
            if metabolite is None:
                invalid_refs.append(ref.getSpecies())
            else:
                stoichiometry[metabolite] += float(ref.getStoichiometry())
        if invalid_refs:
            invalid_reaction_refs += 1
            templates[reaction_id] = SourceReaction(
                "iCY1170_DHA", reaction_id, None, "invalid_blank_species_reference",
                ";".join(sorted(set(invalid_refs))),
            )
            continue
        reaction = Reaction(reaction_id, name=source.getName())
        reaction.add_metabolites(dict(stoichiometry))
        plugin = source.getPlugin("fbc")
        lower_ref = plugin.getLowerFluxBound() if plugin is not None else ""
        upper_ref = plugin.getUpperFluxBound() if plugin is not None else ""
        reaction.lower_bound = parameters.get(lower_ref, -1000.0 if source.getReversible() else 0.0)
        reaction.upper_bound = parameters.get(upper_ref, 1000.0)
        reaction.annotation["hx308.source_model"] = "iCY1170_DHA"
        reaction.annotation["hx308.source_reaction_id"] = reaction_id
        item = SourceReaction("iCY1170_DHA", reaction_id, reaction, "parsed", "")
        templates[reaction_id] = item
        # The provenance-authoritative Level-2 crosswalk uses literal
        # LSQBKT/RSQBKT tokens where the author L3 file uses encoded brackets.
        # This is an alias only; chemistry and IDs in the emitted model still
        # come from the unmodified author L3 reaction.
        legacy_id = (
            reaction_id.replace("(", "_LPAREN_").replace(")", "_RPAREN_")
            .replace("[", "_LSQBKT_").replace("]", "_RSQBKT_")
        )
        templates.setdefault(legacy_id, item)
    return templates, {
        "source_path": path.as_posix(),
        "source_sha256": sha256_file(path),
        "libsbml_errors": document.getNumErrors(),
        "invalid_species": invalid_species,
        "reactions_referencing_invalid_species": invalid_reaction_refs,
        "source_reactions": model.getNumReactions(),
        "parsed_reactions": model.getNumReactions() - invalid_reaction_refs,
    }


def load_cobra_source(path: Path, model_id: str) -> dict[str, SourceReaction]:
    import cobra

    model = cobra.io.read_sbml_model(path)
    result = {}
    for reaction in model.reactions:
        identifier = normalize_reaction_id(reaction.id)
        reaction.id = identifier
        reaction.annotation["hx308.source_model"] = model_id
        reaction.annotation["hx308.source_reaction_id"] = identifier
        result[identifier] = SourceReaction(model_id, identifier, reaction, "parsed", "")
    return result


def parse_members(value: str) -> list[tuple[str, str]]:
    members = []
    for token in value.split(";"):
        model_id, reaction_id = token.split(":", 1)
        members.append((model_id, reaction_id))
    return members


def choose_representative(cluster: dict[str, str]) -> tuple[str, str, str]:
    members = parse_members(cluster["members"])
    for preferred in ("iVS1191", "iCS1079", "iCY1170_DHA"):
        choices = sorted(reaction_id for model_id, reaction_id in members if model_id == preferred)
        if choices:
            policy = "base_iVS_authoritative" if preferred == "iVS1191" else "iCS_preferred_over_invalid_iCY" if preferred == "iCS1079" else "iCY_traceable_L3_only"
            return preferred, choices[0], policy
    raise ValueError(f"Cluster has no recognized member: {cluster}")


def load_localization(path: Path) -> dict[str, dict[str, str]]:
    return {row["gene_id"]: row for row in read_tsv(path)}


def localization_support(gene_id: str, compartments: set[str], row: dict[str, str]) -> tuple[bool, str]:
    wolf = row.get("wolf_primary_compartment", "").lower()
    signal = row.get("tmbed_signal_peptide", "").lower() == "true"
    multipass = row.get("tmbed_multipass", "").lower() == "true"
    if len(compartments) > 1:
        supported = multipass or any(term in wolf for term in ("membrane", "mitochondr", "peroxisom", "endoplasmic"))
        return supported, f"transport_topology:multipass={multipass};wolf={wolf}"
    compartment = next(iter(compartments), "")
    if compartment == "m":
        return "mitochondr" in wolf, f"mitochondrial_positive:wolf={wolf}"
    if compartment == "x":
        return "peroxisom" in wolf, f"peroxisomal_positive:wolf={wolf}"
    if compartment == "e":
        return signal or "extracellular" in wolf, f"secretory_positive:signal={signal};wolf={wolf}"
    if compartment == "c":
        conflict = signal or multipass or any(term in wolf for term in ("extracellular", "mitochondr", "peroxisom", "plasma_membrane", "endoplasmic"))
        return not conflict, f"cytosol_compatible:signal={signal};multipass={multipass};wolf={wolf}"
    return False, f"unsupported_compartment:{compartment};wolf={wolf}"


def _candidate_groups(rows: list[dict[str, str]]) -> dict[str, dict[str, list[dict[str, str]]]]:
    grouped: dict[str, dict[str, list[dict[str, str]]]] = defaultdict(lambda: defaultdict(list))
    for row in rows:
        if row["template_leaf_id"] and row["hx_gene_id"]:
            grouped[row["template_leaf_id"]][row["hx_gene_id"]].append(row)
    return grouped


def _reaction_gene_routes(rows: list[dict[str, str]]) -> dict[str, set[str]]:
    routes: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        if row["hx_gene_id"]:
            routes[row["hx_gene_id"]].add(row["mapping_basis"].split(":", 1)[0])
    return routes


def _map_leaf_candidates(
    rows: list[dict[str, str]],
    compartments: set[str],
    localization: dict[str, dict[str, str]],
) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    groups = _candidate_groups(rows)
    reaction_routes = _reaction_gene_routes(rows)
    mappings: dict[str, list[str]] = {}
    evidence: dict[str, list[str]] = {}
    for leaf, genes in groups.items():
        accepted: list[str] = []
        leaf_evidence: list[str] = []
        for gene, gene_rows in genes.items():
            high_rbh = any(
                row["mapping_basis"] == "Aurli1_direct_RBH_candidate"
                and row["orthology_classification"] == "rbh"
                and row["orthology_quality_tier"] == "high_coverage"
                for row in gene_rows
            )
            ko_route = bool({"HX_KO_to_KEGG_reaction", "HX_KO_to_EC_candidate", "iVS1191_leaf_shared_KO_candidate"} & reaction_routes[gene])
            swiss_strong = any(row["swissprot_evidence_class"] == "strong_full_like" for row in gene_rows)
            loc_ok, loc_note = localization_support(gene, compartments, localization.get(gene, {}))
            if high_rbh and (ko_route or swiss_strong) and loc_ok:
                accepted.append(gene)
                leaf_evidence.append(
                    f"{leaf}->{gene}:high_coverage_RBH+{'KO' if ko_route else 'SwissProt'}+{loc_note}"
                )
        if accepted:
            mappings[leaf] = sorted(set(accepted))
            evidence[leaf] = leaf_evidence
    return mappings, evidence


def _render_mapped_ast(node: ast.AST, mappings: dict[str, list[str]]) -> tuple[str, int, int]:
    if isinstance(node, ast.Name):
        genes = mappings.get(node.id, [])
        if not genes:
            return "", 1, 0
        expression = genes[0] if len(genes) == 1 else "(" + " or ".join(genes) + ")"
        return expression, 1, 1
    if isinstance(node, ast.BoolOp):
        rendered = [_render_mapped_ast(child, mappings) for child in node.values]
        leaf_count = sum(item[1] for item in rendered)
        mapped_count = sum(item[2] for item in rendered)
        if isinstance(node.op, ast.And):
            if any(not item[0] for item in rendered):
                return "", leaf_count, mapped_count
            return "(" + " and ".join(item[0] for item in rendered) + ")", leaf_count, mapped_count
        complete = [item[0] for item in rendered if item[0]]
        if not complete:
            return "", leaf_count, mapped_count
        return "(" + " or ".join(complete) + ")", leaf_count, mapped_count
    return "", 0, 0


def map_template_rule(
    template: dict[str, str],
    candidate_rows: list[dict[str, str]],
    localization: dict[str, dict[str, str]],
) -> MappedRule:
    from cobra.core.gene import GPR

    rule = template["template_gpr"].strip()
    if not rule:
        return MappedRule(template["template_model"], template["template_reaction_id"], "", "", "no_template_gpr", "U", 0, 0, "", "")
    try:
        parsed = GPR.from_string(rule)
    except Exception as error:
        return MappedRule(template["template_model"], template["template_reaction_id"], rule, "", "unparseable_template_gpr", "U", 0, 0, "", str(error))
    compartments = set(item for item in template["compartments"].split(";") if item)
    mappings, evidence = _map_leaf_candidates(candidate_rows, compartments, localization)
    rendered, leaves, mapped = _render_mapped_ast(parsed.body, mappings)
    rendered = rendered[1:-1] if rendered.startswith("(") and rendered.endswith(")") else rendered
    status = "complete_supported_rule" if rendered else "incomplete_leaf_mapping"
    return MappedRule(
        template["template_model"], template["template_reaction_id"], rule, rendered,
        status, "B_supported" if rendered else "U", leaves, mapped,
        ";".join(note for values in evidence.values() for note in values),
        "OR retains only complete supported branches; AND requires every leaf" if rendered else "one or more required leaves unresolved",
    )


def canonical_gpr(rule: str) -> str:
    from cobra.core.gene import GPR

    return str(GPR.from_string(rule)) if rule else ""


def gpr_logically_equivalent(left: str, right: str) -> bool:
    """Compare small GPR expressions by exhaustive knockout truth table."""
    from itertools import combinations
    from cobra.core.gene import GPR

    left_gpr = GPR.from_string(left)
    right_gpr = GPR.from_string(right)
    genes = sorted(set(left_gpr.genes) | set(right_gpr.genes))
    if len(genes) > 12:
        raise ValueError("GPR equivalence guard supports at most 12 genes")
    for size in range(len(genes) + 1):
        for knocked_out in combinations(genes, size):
            knocked_out_set = set(knocked_out)
            if bool(left_gpr.eval(knocked_out_set)) != bool(right_gpr.eval(knocked_out_set)):
                return False
    return True


def reconcile_mapped_rules(rules: list[MappedRule]) -> tuple[str, str, str, str]:
    complete = [rule for rule in rules if rule.status == "complete_supported_rule"]
    if not complete:
        return "", "U", "unresolved", "no complete independently supported template rule"
    canonical = defaultdict(list)
    for rule in complete:
        canonical[canonical_gpr(rule.mapped_rule)].append(rule)
    if len(canonical) == 1:
        value = next(iter(canonical))
        return value, "B_supported", "convergent_or_single_supported_template", ""
    # Different single/OR-only rules can be independent isoenzymes for the same
    # exact chemistry. Complex-rule disagreements remain unresolved.
    simple_genes: set[str] = set()
    for value in canonical:
        parsed = __import__("cobra").core.gene.GPR.from_string(value)
        if " and " in f" {value} ":
            return "", "C_conflict", "boolean_conflict", "supported templates disagree on complex AND structure"
        simple_genes.update(parsed.genes)
    return " or ".join(sorted(simple_genes)), "B_supported", "independent_isoenzyme_union", "distinct fully supported simple rules combined as OR"


def _chemistry_gate(source: SourceReaction, target_model: Any) -> tuple[str, str, str, dict[Any, float], int]:
    """Return status, balance status, note, mapped stoichiometry, new-met count."""
    if source.reaction is None:
        return source.parse_status, "not_tested", source.parse_note, {}, 0
    reaction = source.reaction
    if len(reaction.metabolites) < 1:
        return "empty_reaction", "not_tested", "zero metabolites", {}, 0
    mapped: dict[Any, float] = {}
    new_count = 0
    conflicts = []
    from cobra import Metabolite

    for metabolite, coefficient in reaction.metabolites.items():
        base, compartment = normalize_metabolite_id(metabolite.id)
        if not base or not compartment:
            return "invalid_metabolite_identifier", "not_tested", metabolite.id, {}, 0
        target_id = f"{base}[{compartment}]"
        if target_id in target_model.metabolites:
            target = target_model.metabolites.get_by_id(target_id)
            if metabolite.formula and target.formula and metabolite.formula != target.formula:
                conflicts.append(f"formula:{metabolite.id}:{metabolite.formula}!={target.formula}")
            if metabolite.charge is not None and target.charge is not None and metabolite.charge != target.charge:
                conflicts.append(f"charge:{metabolite.id}:{metabolite.charge}!={target.charge}")
        else:
            if not metabolite.formula or metabolite.charge is None:
                return "new_metabolite_missing_formula_or_charge", "not_tested", metabolite.id, {}, 0
            target = Metabolite(target_id, name=metabolite.name, formula=metabolite.formula, charge=metabolite.charge, compartment=compartment)
            target.annotation.update(metabolite.annotation)
            target.annotation["hx308.union_source_model"] = source.model_id
            new_count += 1
        mapped[target] = coefficient
    if conflicts:
        return "metabolite_identity_conflict", "not_tested", ";".join(conflicts), {}, 0
    probe = reaction.copy()
    probe.subtract_metabolites(dict(probe.metabolites))
    probe.add_metabolites(mapped)
    if probe.boundary:
        return "chemistry_accepted", "boundary_not_mass_balanced_by_design", "", mapped, new_count
    imbalance = probe.check_mass_balance()
    if imbalance:
        return "mass_or_charge_unbalanced", "failed", json.dumps(imbalance, sort_keys=True), {}, 0
    return "chemistry_accepted", "balanced", "", mapped, new_count


def _safe_reaction_id(model: Any, source: SourceReaction) -> tuple[str, str]:
    if source.reaction_id not in model.reactions:
        return source.reaction_id, "no_id_collision"
    prefix = "UICS" if source.model_id == "iCS1079" else "UICY"
    candidate = f"{prefix}_{source.reaction_id}"
    counter = 2
    while candidate in model.reactions:
        candidate = f"{prefix}_{source.reaction_id}_{counter}"
        counter += 1
    return candidate, "source_id_collision_prefixed"


def _copy_reaction_into_model(
    model: Any,
    source: SourceReaction,
    mapped_stoichiometry: dict[Any, float],
    reaction_id: str,
    cluster_id: str,
    gpr: str,
    grade: str,
) -> Any:
    from cobra import Reaction

    original = source.reaction
    reaction = Reaction(reaction_id, name=original.name)
    reaction.lower_bound = original.lower_bound
    reaction.upper_bound = original.upper_bound
    reaction.add_metabolites(mapped_stoichiometry)
    if reaction.boundary and reaction.lower_bound < 0:
        reaction.lower_bound = 0.0  # no new nutrient uptake is opened by union construction
    reaction.gene_reaction_rule = gpr
    reaction.annotation.update(original.annotation)
    reaction.annotation.update({
        "hx308.union_cluster_id": cluster_id,
        "hx308.union_source_model": source.model_id,
        "hx308.union_source_reaction_id": source.reaction_id,
        "hx308.gpr_evidence_grade": grade,
    })
    model.add_reactions([reaction])
    return reaction


def _model_reaction_cluster_map(clusters: list[dict[str, str]]) -> dict[tuple[str, str], str]:
    result = {}
    for cluster in clusters:
        for member in parse_members(cluster["members"]):
            result[member] = cluster["reaction_cluster_id"]
    return result


def apply_comprehensive_scaffold_gprs(
    model: Any,
    *,
    comprehensive_decisions_path: Path,
    lipid_overrides_path: Path,
) -> dict[str, Any]:
    """Replace the old 357-reaction non-lipid core with comprehensive decisions."""
    from cobra.core.gene import GPR
    from cobra.manipulation.delete import remove_genes

    comprehensive = {
        row["reaction_id"]: row
        for row in read_tsv(comprehensive_decisions_path)
        if row["acceptance_state"] == "accepted"
    }
    lipid = {
        row["reaction_id"]: row
        for row in read_tsv(lipid_overrides_path)
        if row["acceptance_state"] == "accepted"
    }
    overlap = set(comprehensive) & set(lipid)
    if overlap:
        raise ValueError(f"Comprehensive non-lipid decisions overlap manual lipid overrides: {sorted(overlap)}")
    missing = sorted((set(comprehensive) | set(lipid)) - {reaction.id for reaction in model.reactions})
    if missing:
        raise ValueError(f"Accepted scaffold decisions reference missing reactions: {missing}")
    remove_genes(model, list(model.genes), remove_reactions=False)
    for reaction in model.reactions:
        reaction.gene_reaction_rule = ""
        for key in list(reaction.annotation):
            if str(key).startswith("hx308.gpr_"):
                reaction.annotation.pop(key, None)
    for reaction_id, row in comprehensive.items():
        reaction = model.reactions.get_by_id(reaction_id)
        reaction.gene_reaction_rule = row["proposed_gpr"]
        reaction.annotation.update({
            "hx308.gpr_decision_id": row["decision_id"],
            "hx308.gpr_evidence_grade": row["evidence_grade"],
            "hx308.gpr_source": row["decision_source"],
            "hx308.gpr_evidence_refs": row["evidence_refs"],
            "hx308.gene_model_risk_policy": "risk_allowed_for_GSMM_but_blocks_ecGEM_parameters",
        })
    for reaction_id, row in lipid.items():
        reaction = model.reactions.get_by_id(reaction_id)
        reaction.gene_reaction_rule = row["accepted_gpr"]
        reaction.annotation.update({
            "hx308.gpr_decision_id": row["override_id"],
            "hx308.gpr_evidence_grade": row["evidence_grade"],
            "hx308.gpr_source": f"manual_lipid_override:{row['override_type']}",
            "hx308.gpr_evidence_refs": row["evidence_refs"],
            "hx308.gene_model_risk_policy": "risk_allowed_for_GSMM_but_blocks_ecGEM_parameters",
        })
    return {
        "comprehensive_nonlipid_reactions": len(comprehensive),
        "manual_lipid_reactions": len(lipid),
        "total_scaffold_gpr_reactions": sum(bool(reaction.gene_reaction_rule) for reaction in model.reactions),
        "scaffold_genes": len(model.genes),
        "interpro_manual_accepted_reactions": sum(
            "manual_reaction_adjudication_of_InterPro_rescue_proposal" in row["decision_source"]
            for row in comprehensive.values()
        ),
        "unique_gene_ids": len({gene for row in comprehensive.values() for gene in GPR.from_string(row["proposed_gpr"]).genes} | {gene for row in lipid.values() for gene in GPR.from_string(row["accepted_gpr"]).genes}),
        "comprehensive_decisions_sha256": sha256_file(comprehensive_decisions_path),
        "lipid_overrides_sha256": sha256_file(lipid_overrides_path),
    }


def _split_annotation_values(value: Any) -> set[str]:
    if isinstance(value, str):
        return {value}
    if isinstance(value, (list, tuple, set)):
        return {str(item) for item in value}
    return set()


def _load_modelseed_compounds(directory: Path) -> dict[str, dict[str, str]]:
    compounds = {}
    for path in sorted(directory.glob("compound_*.tsv")):
        for row in read_tsv(path):
            compounds[row["id"]] = row
    return compounds


def _parse_modelseed_stoichiometry(value: str) -> list[tuple[float, str, int, str]]:
    result = []
    pattern = re.compile(r'^([^:]+):([^:]+):([^:]+):"(.*)"$')
    for token in value.split(";"):
        match = pattern.match(token)
        if not match:
            raise ValueError(f"Unparseable ModelSEED stoichiometry token: {token}")
        result.append((float(match.group(1)), match.group(2), int(match.group(3)), match.group(4)))
    return result


def _stoichiometry_signature(stoichiometry: dict[Any, float]) -> tuple[tuple[str, float], ...]:
    values = {metabolite.id: coefficient for metabolite, coefficient in stoichiometry.items() if abs(coefficient) > 1e-12}
    if not values:
        return ()
    scale = min(abs(value) for value in values.values())
    forward = tuple(sorted((identifier, round(value / scale, 9)) for identifier, value in values.items()))
    reverse = tuple(sorted((identifier, round(-value / scale, 9)) for identifier, value in values.items()))
    return min(forward, reverse)


def add_external_kegg_chemistry(
    model: Any,
    *,
    chemistry_audit_path: Path,
    candidate_universe_path: Path,
    modelseed_directory: Path,
    localization_path: Path,
) -> tuple[list[dict[str, Any]], list[str]]:
    """Add balanced three-reference-external chemistry with single-KO GPR logic.

    Multiple HX genes carrying the same reaction-resolved KO are legitimate
    isoenzyme candidates and are joined by OR.  Multi-KO reactions remain
    unresolved because KO-to-reaction membership does not specify complex
    stoichiometry or Boolean logic.
    """
    from cobra import Metabolite, Reaction

    audit_rows = read_tsv(chemistry_audit_path)
    universe = {row["gene_id"]: row for row in read_tsv(candidate_universe_path)}
    compounds = _load_modelseed_compounds(modelseed_directory)
    localization = load_localization(localization_path)
    seed_lookup: dict[str, list[Any]] = defaultdict(list)
    kegg_lookup: dict[str, list[Any]] = defaultdict(list)
    for metabolite in model.metabolites:
        for identifier in _split_annotation_values(metabolite.annotation.get("seed.compound")):
            seed_lookup[identifier].append(metabolite)
        for identifier in _split_annotation_values(metabolite.annotation.get("kegg.compound")):
            kegg_lookup[identifier].append(metabolite)
    existing_signatures = {_stoichiometry_signature(reaction.metabolites): reaction.id for reaction in model.reactions}
    output: list[dict[str, Any]] = []
    added: list[str] = []
    for row in audit_rows:
        reaction_id = row["kegg_reaction_id"]
        record = {
            "kegg_reaction_id": reaction_id,
            "selected_modelseed_reaction_id": row["selected_modelseed_reaction_id"],
            "ko_ids": row["ko_ids"],
            "candidate_gene_ids": row["gene_ids"],
            "accepted_gene_ids": "",
            "chemistry_state": row["chemistry_state"],
            "chemistry_status": "not_eligible",
            "gpr_status": "unresolved",
            "union_reaction_id": "",
            "model_action": "queue_only",
            "mapped_compounds": "",
            "new_metabolites": "",
            "mass_charge_status": f"{row['mass_balance_status']};{row['charge_balance_status']}",
            "evidence_grade": "U",
            "notes": row["reason"],
        }
        if row["chemistry_state"] != "A_balanced_database_chemistry_candidate":
            output.append(record)
            continue
        if int(row["ko_count"]) != 1:
            record.update({"chemistry_status": "balanced", "evidence_grade": "C_candidate", "notes": "multi_KO_boolean_logic_unresolved"})
            output.append(record)
            continue
        accepted_genes = []
        evidence_notes = []
        for gene_id in row["gene_ids"].split(";"):
            evidence = universe.get(gene_id, {})
            specific = set(evidence.get("specific_reactions_outside_all_references", "").split(";"))
            loc_ok, loc_note = localization_support(gene_id, {"c"}, localization.get(gene_id, {}))
            tier_ok = evidence.get("candidate_tier") in {
                "A_reaction_resolved_multi_evidence", "B_ec_or_transport_resolved_multi_evidence"
            }
            if gene_id != "A6800" and evidence.get("excluded_from_gpr") == "false" and reaction_id in specific and tier_ok and loc_ok:
                accepted_genes.append(gene_id)
                evidence_notes.append(f"{gene_id}:{evidence.get('candidate_tier')}:{loc_note}:risk={evidence.get('gene_model_risks') or 'none'}")
        if not accepted_genes:
            record.update({"chemistry_status": "balanced", "evidence_grade": "C_candidate", "notes": "no compartment-compatible reaction-resolved HX gene"})
            output.append(record)
            continue
        try:
            parsed = _parse_modelseed_stoichiometry(row["selected_stoichiometry"])
        except ValueError as error:
            record.update({"chemistry_status": "parse_failed", "notes": str(error)})
            output.append(record)
            continue
        stoichiometry: dict[Any, float] = defaultdict(float)
        new_metabolites: list[Any] = []
        mapping_notes = []
        failed = ""
        for coefficient, cpd_id, _index, source_name in parsed:
            compound = compounds.get(cpd_id)
            if compound is None or not compound.get("formula") or compound.get("charge") in {"", "null"}:
                failed = f"missing_current_ModelSEED_compound:{cpd_id}"
                break
            candidates = [item for item in seed_lookup.get(cpd_id, []) if item.compartment == "c"]
            if not candidates:
                aliases = compound.get("aliases", "")
                kegg_ids = re.findall(r"(?:^|\|)KEGG:\s*([^|]+)", aliases)
                expanded = [identifier.strip() for value in kegg_ids for identifier in value.split(";")]
                candidates = list({item for identifier in expanded for item in kegg_lookup.get(identifier, []) if item.compartment == "c"})
            if len(candidates) > 1:
                failed = f"ambiguous_compound_crosswalk:{cpd_id}:{','.join(sorted(item.id for item in candidates))}"
                break
            if candidates:
                metabolite = candidates[0]
                if metabolite.formula and metabolite.formula != compound["formula"]:
                    failed = f"compound_formula_conflict:{cpd_id}:{metabolite.formula}!={compound['formula']}"
                    break
                mapping_notes.append(f"{cpd_id}->{metabolite.id}")
            else:
                identifier = f"ms_{cpd_id}[c]"
                metabolite = Metabolite(
                    identifier, name=compound.get("name") or source_name,
                    formula=compound["formula"], charge=int(float(compound["charge"])), compartment="c",
                )
                metabolite.annotation.update({"seed.compound": cpd_id, "hx308.union_source": "ModelSEED_v1.1.2"})
                new_metabolites.append(metabolite)
                seed_lookup[cpd_id].append(metabolite)
                mapping_notes.append(f"{cpd_id}->{identifier}:new")
            stoichiometry[metabolite] += coefficient
        if failed:
            # Roll back lookup entries for not-yet-added compounds.
            for metabolite in new_metabolites:
                seed_lookup[metabolite.annotation["seed.compound"]].remove(metabolite)
            record.update({"chemistry_status": "compound_crosswalk_failed", "notes": failed})
            output.append(record)
            continue
        probe = Reaction("probe")
        probe.add_metabolites(dict(stoichiometry))
        imbalance = probe.check_mass_balance()
        signature = _stoichiometry_signature(stoichiometry)
        if imbalance:
            for metabolite in new_metabolites:
                seed_lookup[metabolite.annotation["seed.compound"]].remove(metabolite)
            record.update({"chemistry_status": "post_crosswalk_unbalanced", "notes": json.dumps(imbalance, sort_keys=True)})
            output.append(record)
            continue
        if signature in existing_signatures:
            for metabolite in new_metabolites:
                seed_lookup[metabolite.annotation["seed.compound"]].remove(metabolite)
            record.update({
                "chemistry_status": "duplicate_existing_chemistry",
                "model_action": "do_not_add_duplicate",
                "mapped_compounds": ";".join(mapping_notes),
                "notes": f"duplicate_of={existing_signatures[signature]}",
            })
            output.append(record)
            continue
        union_id = f"KEX_{reaction_id}"
        if union_id in model.reactions:
            union_id = f"KEX_{row['selected_modelseed_reaction_id']}_{reaction_id}"
        reaction = Reaction(union_id, name=row["selected_modelseed_name"])
        reaction.add_metabolites(dict(stoichiometry))
        reversibility = row["selected_reversibility"]
        reaction.lower_bound = -1000.0 if reversibility in {"=", "<", "?"} else 0.0
        reaction.upper_bound = 1000.0 if reversibility in {"=", ">", "?"} else 0.0
        final_gpr = " or ".join(sorted(set(accepted_genes)))
        reaction.gene_reaction_rule = final_gpr
        reaction.annotation.update({
            "kegg.reaction": reaction_id,
            "seed.reaction": row["selected_modelseed_reaction_id"],
            "hx308.union_source_model": "KEGG_KO_plus_ModelSEED_v1.1.2",
            "hx308.gpr_evidence_grade": "B_supported",
            "hx308.gene_model_risk_policy": "risk_allowed_for_GSMM_but_blocks_ecGEM_parameters",
        })
        model.add_reactions([reaction])
        existing_signatures[signature] = union_id
        added.append(union_id)
        record.update({
            "accepted_gene_ids": ";".join(sorted(set(accepted_genes))),
            "chemistry_status": "balanced_and_crosswalked",
            "gpr_status": "B_supported_single_KO_isoenzyme_OR",
            "union_reaction_id": union_id,
            "model_action": "add_external_balanced_reaction",
            "mapped_compounds": ";".join(mapping_notes),
            "new_metabolites": ";".join(metabolite.id for metabolite in new_metabolites),
            "evidence_grade": "B_supported",
            "notes": ";".join(evidence_notes),
        })
        output.append(record)
    return output, added


def merge_authoritative_external_patch(
    model: Any,
    *,
    patch_model_path: Path,
    reaction_patch_path: Path,
    candidate_adjudication_path: Path,
    patch_summary_path: Path,
) -> tuple[list[dict[str, str]], list[str], dict[str, Any]]:
    """Merge only patch reactions explicitly marked ``integration_ready``."""
    import cobra
    from cobra import Metabolite, Reaction

    candidate_rows = read_tsv(candidate_adjudication_path)
    reaction_rows = read_tsv(reaction_patch_path)
    patch_summary = json.loads(patch_summary_path.read_text(encoding="utf-8"))
    patch_model = cobra.io.read_sbml_model(patch_model_path)
    by_id = {reaction.id: reaction for reaction in patch_model.reactions}
    existing = {_stoichiometry_signature(reaction.metabolites): reaction.id for reaction in model.reactions}
    integration_rows = [row for row in reaction_rows if row["integration_ready"].lower() == "true"]
    added: list[str] = []
    for row in integration_rows:
        source = by_id.get(row["model_reaction_id"])
        if source is None:
            raise ValueError(f"Patch reaction absent from patch SBML: {row['model_reaction_id']}")
        mapped: dict[Any, float] = {}
        for metabolite, coefficient in source.metabolites.items():
            if metabolite.id in model.metabolites:
                target = model.metabolites.get_by_id(metabolite.id)
                if target.formula and metabolite.formula and target.formula != metabolite.formula:
                    raise ValueError(f"Patch formula conflict {metabolite.id}: {target.formula}!={metabolite.formula}")
                if target.charge is not None and metabolite.charge is not None and target.charge != metabolite.charge:
                    raise ValueError(f"Patch charge conflict {metabolite.id}: {target.charge}!={metabolite.charge}")
            else:
                if not metabolite.formula or metabolite.charge is None:
                    raise ValueError(f"Patch metabolite lacks formula/charge: {metabolite.id}")
                target = Metabolite(
                    metabolite.id, name=metabolite.name, formula=metabolite.formula,
                    charge=metabolite.charge, compartment=metabolite.compartment,
                )
                target.annotation.update(metabolite.annotation)
            mapped[target] = coefficient
        probe = Reaction("probe")
        probe.add_metabolites(mapped)
        imbalance = probe.check_mass_balance()
        if imbalance:
            raise ValueError(f"Patch reaction became unbalanced: {source.id} {imbalance}")
        signature = _stoichiometry_signature(mapped)
        if signature in existing:
            raise ValueError(f"Patch duplicates active union chemistry: {source.id} vs {existing[signature]}")
        reaction = Reaction(source.id, name=source.name)
        reaction.add_metabolites(mapped)
        reaction.lower_bound = float(row["lower_bound"])
        reaction.upper_bound = float(row["upper_bound"])
        reaction.gene_reaction_rule = row["gpr"]
        reaction.annotation.update(source.annotation)
        reaction.annotation.update({
            "hx308.union_source_model": "authoritative_external_chemistry_patch",
            "hx308.union_source_reaction_id": source.id,
            "hx308.gpr_evidence_grade": row["evidence_grade"],
            "hx308.gpr_evidence_refs": row["evidence_refs"],
            "hx308.gene_model_risk_policy": "risk_allowed_for_GSMM_but_blocks_ecGEM_parameters",
        })
        model.add_reactions([reaction])
        existing[signature] = reaction.id
        added.append(reaction.id)
    return candidate_rows, added, {
        "authority": "external_chemistry_patch candidate_adjudication + reaction_patch",
        "input_candidates": len(candidate_rows),
        "patch_reactions": len(reaction_rows),
        "integration_ready_rows": len(integration_rows),
        "active_reactions_merged": len(added),
        "direction_pending_not_merged": sum(
            row["integration_ready"].lower() != "true" and "direction_pending" in row["direction_policy"]
            for row in reaction_rows
        ),
        "accepted_patch_genes": patch_summary.get("accepted_patch_genes"),
        "patch_summary": patch_summary,
        "input_hashes": {
            "patch_model": sha256_file(patch_model_path),
            "reaction_patch": sha256_file(reaction_patch_path),
            "candidate_adjudication": sha256_file(candidate_adjudication_path),
            "patch_summary": sha256_file(patch_summary_path),
        },
    }


def build_union(
    *,
    base_model_path: Path,
    ics_path: Path,
    icy_path: Path,
    clusters_path: Path,
    templates_path: Path,
    candidates_path: Path,
    localization_path: Path,
    comprehensive_decisions_path: Path,
    lipid_overrides_path: Path,
    metabolic_candidate_universe_path: Path,
    external_patch_model_path: Path,
    external_patch_reactions_path: Path,
    external_patch_candidate_adjudication_path: Path,
    external_patch_summary_path: Path,
    swissprot_homology_path: Path,
    eggnog_annotations_path: Path,
    full_ko_evidence_path: Path,
    full_reaction_candidates_path: Path,
    output_model_path: Path,
) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], Any]:
    import cobra

    model = cobra.io.read_sbml_model(base_model_path)
    scaffold_gpr_layer = apply_comprehensive_scaffold_gprs(
        model,
        comprehensive_decisions_path=comprehensive_decisions_path,
        lipid_overrides_path=lipid_overrides_path,
    )
    base_reaction_count = len(model.reactions)
    base_metabolite_count = len(model.metabolites)
    base_gene_count = len(model.genes)
    base_rules = {reaction.id: reaction.gene_reaction_rule for reaction in model.reactions if reaction.gene_reaction_rule}
    clusters = read_tsv(clusters_path)
    templates = read_tsv(templates_path)
    candidate_rows = read_tsv(candidates_path)
    localization = load_localization(localization_path)
    template_by_member = {(row["template_model"], row["template_reaction_id"]): row for row in templates}
    candidates_by_member: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in candidate_rows:
        candidates_by_member[(row["template_model"], row["template_reaction_id"])].append(row)
    ics = load_cobra_source(ics_path, "iCS1079")
    icy, icy_audit = load_icy_traceable(icy_path)
    sources = {"iCS1079": ics, "iCY1170_DHA": icy}
    cluster_rows: list[dict[str, Any]] = []
    decisions: list[dict[str, Any]] = []
    added_reaction_ids: list[str] = []

    for cluster in clusters:
        cluster_id = cluster["reaction_cluster_id"]
        members = parse_members(cluster["members"])
        rep_model, rep_reaction, rep_policy = choose_representative(cluster)
        mapped_rules = []
        for member in members:
            template = template_by_member.get(member)
            if template is not None:
                mapped_rules.append(map_template_rule(template, candidates_by_member[member], localization))
        mapped_gpr, grade, logic_class, conflict_note = reconcile_mapped_rules(mapped_rules)
        lipid_locked = bool(cluster["lipid_categories"].strip())
        union_reaction_id = rep_reaction if rep_model == "iVS1191" else ""
        chemistry_status = "base_iVS_existing" if rep_model == "iVS1191" else "not_tested"
        balance_status = "inherited_iVS" if rep_model == "iVS1191" else "not_tested"
        duplicate_status = "cluster_contains_iVS" if rep_model == "iVS1191" else "no_iVS_cluster_member"
        chemistry_note = ""
        action = "retain_base"
        source_metabolites_added = 0

        if rep_model == "iVS1191":
            if rep_reaction in base_rules:
                mapped_gpr = base_rules[rep_reaction]
                grade = model.reactions.get_by_id(rep_reaction).annotation.get("hx308.gpr_evidence_grade", "B_supported")
                if isinstance(grade, list):
                    grade = grade[0]
                logic_class = "preserved_high_confidence_core_or_manual_lipid"
                conflict_note = "three-model mapping cannot override accepted core/lipid adjudication"
            elif lipid_locked:
                grade = "C_candidate"
                conflict_note = ";".join(filter(None, [conflict_note, "lipid_cluster_requires_existing_manual_override; no cross-template auto-acceptance"]))
                action = "retain_base_without_union_gpr"
            elif mapped_gpr:
                reaction = model.reactions.get_by_id(rep_reaction)
                reaction.gene_reaction_rule = mapped_gpr
                reaction.annotation["hx308.union_cluster_id"] = cluster_id
                reaction.annotation["hx308.gpr_evidence_grade"] = grade
                action = "add_union_gpr_to_base_reaction"
                base_rules[rep_reaction] = mapped_gpr
            else:
                action = "retain_base_without_union_gpr"
        else:
            ordered_members = sorted(
                (member for member in members if member[0] in sources),
                key=lambda member: ({"iCS1079": 0, "iCY1170_DHA": 1}[member[0]], member[1]),
            )
            evaluated = []
            for source_model, source_reaction_id in ordered_members:
                source_item = sources[source_model].get(source_reaction_id)
                if source_item is None:
                    evaluated.append((source_model, source_reaction_id, None, "source_reaction_missing", "not_tested", f"{source_model}:{source_reaction_id} absent from parsed source", {}, 0))
                    continue
                status, balance, note, stoich, new_mets = _chemistry_gate(source_item, model)
                evaluated.append((source_model, source_reaction_id, source_item, status, balance, note, stoich, new_mets))
            selected = next((item for item in evaluated if item[3] == "chemistry_accepted"), evaluated[0] if evaluated else None)
            if selected is None:
                chemistry_status = "source_reaction_missing"
                chemistry_note = "no iCS/iCY member available"
                action = "reject"
            else:
                selected_model, selected_reaction_id, source, chemistry_status, balance_status, chemistry_note, mapped_stoich, source_metabolites_added = selected
                if (selected_model, selected_reaction_id) != (rep_model, rep_reaction):
                    rep_policy += ";fallback_after_primary_chemistry_gate"
                    rep_model, rep_reaction = selected_model, selected_reaction_id
                rejected_notes = [f"{item[0]}:{item[1]}={item[3]}" for item in evaluated if item is not selected]
                if rejected_notes:
                    chemistry_note = ";".join(filter(None, [chemistry_note, "alternatives:" + ",".join(rejected_notes)]))
                if lipid_locked:
                    grade = "C_candidate"
                    conflict_note = ";".join(filter(None, [conflict_note, "lipid_cluster_requires_manual_reaction_adjudication"]))
                    action = "reject_lipid_without_manual_override"
                elif chemistry_status == "chemistry_accepted" and mapped_gpr and source is not None:
                    union_reaction_id, duplicate_status = _safe_reaction_id(model, source)
                    _copy_reaction_into_model(model, source, mapped_stoich, union_reaction_id, cluster_id, mapped_gpr, grade)
                    added_reaction_ids.append(union_reaction_id)
                    action = "add_balanced_reaction_with_supported_gpr"
                elif chemistry_status == "chemistry_accepted":
                    action = "reject_chemistry_without_supported_gpr"
                else:
                    action = "reject_chemistry_gate"

        decision_state = "accepted" if mapped_gpr and action in {"retain_base", "add_union_gpr_to_base_reaction", "add_balanced_reaction_with_supported_gpr"} else "unresolved"
        accepted_genes = ""
        if mapped_gpr and decision_state == "accepted":
            from cobra.core.gene import GPR
            accepted_genes = ";".join(sorted(GPR.from_string(mapped_gpr).genes))
        decisions.append({
            "decision_id": f"UNION_GPR_{cluster_id}",
            "reaction_cluster_id": cluster_id,
            "union_reaction_id": union_reaction_id,
            "representative_model": rep_model,
            "representative_reaction_id": rep_reaction,
            "template_models_considered": ";".join(sorted({item.model_id for item in mapped_rules})),
            "template_rules": " || ".join(f"{item.model_id}:{item.template_rule}" for item in mapped_rules if item.template_rule),
            "mapped_rules": " || ".join(f"{item.model_id}:{item.mapped_rule}" for item in mapped_rules if item.mapped_rule),
            "final_gpr": mapped_gpr if decision_state == "accepted" else "",
            "evidence_grade": grade,
            "decision_state": decision_state,
            "logic_class": logic_class,
            "accepted_gene_ids": accepted_genes,
            "evidence_refs": ";".join(item.evidence for item in mapped_rules if item.evidence),
            "conflict_note": conflict_note,
            "curator": "automated_union_policy_pending_independent_review",
        })
        cluster_rows.append({
            "reaction_cluster_id": cluster_id,
            "cluster_models": cluster["models"],
            "members": cluster["members"],
            "crosswalk_bases": cluster["crosswalk_bases"],
            "representative_model": rep_model,
            "representative_reaction_id": rep_reaction,
            "representative_policy": rep_policy,
            "chemistry_status": chemistry_status,
            "chemistry_note": chemistry_note,
            "mass_charge_status": balance_status,
            "duplicate_status": duplicate_status,
            "gpr_status": decision_state,
            "gpr_grade": grade,
            "mapped_gpr": mapped_gpr,
            "union_reaction_id": union_reaction_id,
            "model_action": action,
            "source_metabolites_added": source_metabolites_added if action == "add_balanced_reaction_with_supported_gpr" else 0,
            "lipid_categories": cluster["lipid_categories"],
            "notes": conflict_note,
        })

    external_rows, external_added, external_patch_audit = merge_authoritative_external_patch(
        model,
        patch_model_path=external_patch_model_path,
        reaction_patch_path=external_patch_reactions_path,
        candidate_adjudication_path=external_patch_candidate_adjudication_path,
        patch_summary_path=external_patch_summary_path,
    )
    represented = {row["union_reaction_id"] for row in decisions if row["union_reaction_id"]}
    cluster_map = _model_reaction_cluster_map(clusters)
    for reaction in model.reactions:
        if not reaction.gene_reaction_rule or reaction.id in represented:
            continue
        source_model = reaction.annotation.get("hx308.union_source_model", "iVS1191")
        if isinstance(source_model, list):
            source_model = source_model[0]
        source_id = reaction.annotation.get("hx308.union_source_reaction_id", reaction.id)
        if isinstance(source_id, list):
            source_id = source_id[0]
        cluster_id = reaction.annotation.get("hx308.union_cluster_id", "")
        if isinstance(cluster_id, list):
            cluster_id = cluster_id[0]
        if not cluster_id and source_model == "iVS1191":
            cluster_id = cluster_map.get(("iVS1191", reaction.id), "")
        grade = reaction.annotation.get("hx308.gpr_evidence_grade", "B_supported")
        if isinstance(grade, list):
            grade = grade[0]
        from cobra.core.gene import GPR
        decisions.append({
            "decision_id": f"UNION_MODEL_GPR_{reaction.id}",
            "reaction_cluster_id": cluster_id,
            "union_reaction_id": reaction.id,
            "representative_model": str(source_model),
            "representative_reaction_id": str(source_id),
            "template_models_considered": str(source_model),
            "template_rules": "",
            "mapped_rules": reaction.gene_reaction_rule,
            "final_gpr": reaction.gene_reaction_rule,
            "evidence_grade": str(grade),
            "decision_state": "accepted",
            "logic_class": "supplemental_nonrepresentative_or_external_union_reaction",
            "accepted_gene_ids": ";".join(sorted(GPR.from_string(reaction.gene_reaction_rule).genes)),
            "evidence_refs": str(reaction.annotation.get("hx308.gpr_evidence_refs", source_model)),
            "conflict_note": "",
            "curator": "automated_union_policy_pending_independent_review",
        })
    from gsmm.model_build.annotations import AnnotationEvidencePaths, enrich_stage1_annotations, write_annotation_enrichment_report

    annotation_result = enrich_stage1_annotations(
        model,
        AnnotationEvidencePaths(
            ko_consensus=full_ko_evidence_path,
            swissprot_homology=swissprot_homology_path,
            eggnog_annotations=eggnog_annotations_path,
            localization_topology=localization_path,
            reaction_candidates=full_reaction_candidates_path,
        ),
    )
    annotation_report_directory = output_model_path.parent / "annotation_enrichment"
    write_annotation_enrichment_report(annotation_result, annotation_report_directory)
    model.id = "iHX308_GEM_v0_1_multireference_union_draft"
    model.name = "HX-308 multireference union draft"
    output_model_path.parent.mkdir(parents=True, exist_ok=True)
    cobra.io.write_sbml_model(model, output_model_path)
    summary = {
        "status": "draft_not_release_accepted",
        "scope": "three-reference authoritative chemistry union with evidence-gated HX GPRs",
        "cluster_count": len(clusters),
        "base": {"reactions": base_reaction_count, "metabolites": base_metabolite_count, "genes": base_gene_count},
        "union": {"reactions": len(model.reactions), "metabolites": len(model.metabolites), "genes": len(model.genes)},
        "added": {
            "reactions": len(model.reactions) - base_reaction_count,
            "metabolites": len(model.metabolites) - base_metabolite_count,
            "genes": len(model.genes) - base_gene_count,
        },
        "reactions_with_gpr": sum(bool(reaction.gene_reaction_rule) for reaction in model.reactions),
        "unique_hx_genes_in_gpr": len(model.genes),
        "cluster_action_counts": dict(sorted(Counter(row["model_action"] for row in cluster_rows).items())),
        "chemistry_status_counts": dict(sorted(Counter(row["chemistry_status"] for row in cluster_rows).items())),
        "gpr_grade_counts": dict(sorted(Counter(row["gpr_grade"] for row in cluster_rows).items())),
        "gpr_decision_state_counts": dict(sorted(Counter(row["decision_state"] for row in decisions).items())),
        "gpr_decision_grade_counts": dict(sorted(Counter(row["evidence_grade"] for row in decisions).items())),
        "candidate_gene_space": 1452,
        "candidate_gene_fraction_accepted": len(model.genes) / 1452,
        "full_metabolic_candidate_universe": 5007,
        "full_metabolic_candidate_fraction_in_union_gpr": len(model.genes) / 5007,
        "authoritative_external_patch": external_patch_audit,
        "interpro_rescue_policy": {
            "reaction_level_proposals": 15,
            "manually_adjudicated_and_accepted": scaffold_gpr_layer["interpro_manual_accepted_reactions"],
            "automatically_accepted": 0,
            "policy": "InterPro evidence alone never auto-enters; the 15 proposals were accepted only through the comprehensive manual reaction gate.",
        },
        "scaffold_gpr_layer": scaffold_gpr_layer,
        "annotation_enrichment": {
            "evidence_scope": "full_5473_KO_gene_and_1447_reaction_resource_tables",
            "counts": annotation_result["counts"],
            "report_directory": annotation_report_directory.as_posix(),
        },
        "icy_traceable_parser": icy_audit,
        "safety": {
            "template_GPRs_not_blindly_copied": True,
            "new_internal_reactions_require_balance_and_supported_complete_GPR": True,
            "new_boundary_uptake_closed": True,
            "mass_unbalanced_or_unparseable_reactions_rejected": True,
            "manual_lipid_core_never_overridden": True,
        },
        "inputs": {
            "base_model": {"path": base_model_path.as_posix(), "sha256": sha256_file(base_model_path)},
            "iCS1079": {"path": ics_path.as_posix(), "sha256": sha256_file(ics_path)},
            "iCY1170_DHA_L3": {"path": icy_path.as_posix(), "sha256": sha256_file(icy_path)},
            "clusters": {"path": clusters_path.as_posix(), "sha256": sha256_file(clusters_path)},
            "templates": {"path": templates_path.as_posix(), "sha256": sha256_file(templates_path)},
            "candidates": {"path": candidates_path.as_posix(), "sha256": sha256_file(candidates_path)},
            "comprehensive_scaffold_gprs": {"path": comprehensive_decisions_path.as_posix(), "sha256": sha256_file(comprehensive_decisions_path)},
            "manual_lipid_overrides": {"path": lipid_overrides_path.as_posix(), "sha256": sha256_file(lipid_overrides_path)},
            "external_patch_model": {"path": external_patch_model_path.as_posix(), "sha256": sha256_file(external_patch_model_path)},
            "external_patch_reactions": {"path": external_patch_reactions_path.as_posix(), "sha256": sha256_file(external_patch_reactions_path)},
            "external_patch_candidate_adjudication": {"path": external_patch_candidate_adjudication_path.as_posix(), "sha256": sha256_file(external_patch_candidate_adjudication_path)},
            "metabolic_candidate_universe": {"path": metabolic_candidate_universe_path.as_posix(), "sha256": sha256_file(metabolic_candidate_universe_path)},
            "full_ko_evidence": {"path": full_ko_evidence_path.as_posix(), "sha256": sha256_file(full_ko_evidence_path)},
            "full_reaction_candidates": {"path": full_reaction_candidates_path.as_posix(), "sha256": sha256_file(full_reaction_candidates_path)},
        },
        "output_model": {"path": output_model_path.as_posix(), "sha256": sha256_file(output_model_path)},
    }
    return summary, cluster_rows, decisions, external_rows, model


def model_gpr_coverage(model: Any) -> list[dict[str, Any]]:
    from cobra.core.gene import GPR

    rows = []
    for reaction in sorted(model.reactions, key=lambda item: item.id):
        grade = reaction.annotation.get("hx308.gpr_evidence_grade", "")
        source = reaction.annotation.get("hx308.union_source_model", reaction.annotation.get("hx308.gpr_source", "iVS1191_scaffold"))
        source_id = reaction.annotation.get("hx308.union_source_reaction_id", reaction.id)
        cluster = reaction.annotation.get("hx308.union_cluster_id", "")
        confidence = reaction.annotation.get("hx308.confidence_score", "")
        review = reaction.annotation.get("hx308.review_status", "")
        active = str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
        candidates = reaction.annotation.get(
            "hx308.candidate_gene_ids",
            reaction.annotation.get("hx308.incomplete_gpr_candidate_genes", ""),
        )
        for name, value in (("grade", grade), ("source", source), ("source_id", source_id), ("cluster", cluster)):
            if isinstance(value, list):
                if name == "grade": grade = ";".join(map(str, value))
                elif name == "source": source = ";".join(map(str, value))
                elif name == "source_id": source_id = ";".join(map(str, value))
                else: cluster = ";".join(map(str, value))
        if isinstance(confidence, list):
            confidence = ";".join(map(str, confidence))
        if isinstance(review, list):
            review = ";".join(map(str, review))
        if isinstance(candidates, list):
            candidates = ";".join(map(str, candidates))
        formal_gpr = reaction.gene_reaction_rule
        if formal_gpr and not active:
            coverage_state = "disabled_formal_gpr_error"
        elif formal_gpr and (
            "curated" in str(review).lower()
            or "manual" in str(source).lower()
            or str(grade) == "A_curated"
        ):
            coverage_state = "curated_or_adjudicated_active_gpr"
        elif formal_gpr:
            coverage_state = "provisional_active_gpr"
        elif candidates and not active:
            coverage_state = "disabled_candidate_genes"
        elif candidates:
            coverage_state = "incomplete_candidate_genes"
        else:
            coverage_state = "unresolved_or_nonenzymatic"
        rows.append({
            "reaction_id": reaction.id,
            "reaction_name": reaction.name,
            "gpr": reaction.gene_reaction_rule,
            "gene_count": len(GPR.from_string(reaction.gene_reaction_rule).genes) if reaction.gene_reaction_rule else 0,
            "evidence_grade": grade,
            "source_model": source,
            "source_reaction_id": source_id,
            "reaction_cluster_id": cluster,
            "confidence_score": confidence,
            "review_status": review,
            "simulation_active": str(active).lower(),
            "candidate_gene_ids": candidates,
            "coverage_state": coverage_state,
        })
    return rows


def demote_disabled_formal_gprs(model: Any) -> int:
    """Keep disabled repair mappings as candidate genes, never formal Boolean GPRs.

    Zero-bound reactions are retained in the full GENRE so their chemistry and
    evidence can be repaired later.  A provisional Boolean rule on such a
    reaction is not an accepted genotype-to-phenotype assertion, especially
    for processive Pfa/FAS systems whose template component granularity may be
    incompatible with the HX-308 manual system-level rule.
    """
    from cobra.core.gene import GPR

    demoted = 0
    for reaction in model.reactions:
        active = str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
        if active or not reaction.gene_reaction_rule:
            continue
        genes = sorted(GPR.from_string(reaction.gene_reaction_rule).genes)
        existing = reaction.annotation.get("hx308.candidate_gene_ids", [])
        if isinstance(existing, str):
            existing = [item for item in existing.replace(",", ";").split(";") if item]
        reaction.annotation["hx308.candidate_gene_ids"] = sorted(set(existing) | set(genes))
        reaction.annotation["hx308.formal_gpr_state"] = "demoted_disabled_candidate_only"
        reaction.gene_reaction_rule = ""
        demoted += 1
    return demoted


def synchronize_full_draft_ledger(model: Any, ledger: list[dict[str, Any]]) -> dict[str, int]:
    """Separate proposed rules from adopted GPRs and synchronize candidates.

    `final_gpr` is reserved for a rule that is identical to the formal SBML
    rule. Template alternatives, disabled chemistry, and incomplete complexes
    remain fully traceable through `proposed_gpr` plus candidate gene IDs.
    """
    from cobra.core.gene import GPR

    candidate_by_reaction: dict[str, set[str]] = defaultdict(set)
    for row in ledger:
        proposed = row.get("proposed_gpr", "") or row.get("final_gpr", "")
        candidates = set(filter(None, str(row.get("candidate_gene_ids", "")).split(";")))
        if proposed:
            candidates.update(GPR.from_string(proposed).genes)
        reaction_id = row.get("model_reaction_id", "")
        reaction = model.reactions.get_by_id(reaction_id) if reaction_id and reaction_id in model.reactions else None
        inactive_pks_granularity_conflict = bool(reaction) and (
            str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false"
            and (
                "polyketide synthase pathway" in reaction.name.lower()
                or reaction.id.startswith(("KSK", "SLI1362"))
            )
        )
        if inactive_pks_granularity_conflict and proposed:
            proposed = ""
            row["gpr_status"] = "candidate_genes_boolean_unresolved_Pfa_PKS_granularity"
            row["notes"] = ";".join(filter(None, [row.get("notes", ""), "candidate Boolean removed; genes retained because processive Pfa/PKS granularity is unresolved"]))
        row["proposed_gpr"] = proposed
        row["candidate_gene_ids"] = ";".join(sorted(candidates))
        if reaction:
            candidate_by_reaction[reaction_id].update(candidates)

    adopted_rows = 0
    superseded_rows = 0
    for row in ledger:
        reaction_id = row.get("model_reaction_id", "")
        reaction = model.reactions.get_by_id(reaction_id) if reaction_id and reaction_id in model.reactions else None
        proposed = row["proposed_gpr"]
        formal = canonical_gpr(reaction.gene_reaction_rule) if reaction and reaction.gene_reaction_rule else ""
        active = bool(reaction) and str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
        if proposed and active and canonical_gpr(proposed) == formal:
            row["final_gpr"] = formal
            adopted_rows += 1
        else:
            row["final_gpr"] = ""
            if proposed and reaction:
                superseded_rows += 1
                if "candidate" not in row["gpr_status"].lower():
                    row["gpr_status"] = f"{row['gpr_status']}+candidate_not_adopted_or_superseded"

    for reaction_id, candidates in candidate_by_reaction.items():
        reaction = model.reactions.get_by_id(reaction_id)
        formal_genes = set(GPR.from_string(reaction.gene_reaction_rule).genes) if reaction.gene_reaction_rule else set()
        candidate_only = sorted(candidates - formal_genes)
        if candidate_only:
            existing = reaction.annotation.get("hx308.candidate_gene_ids", [])
            if isinstance(existing, str):
                existing = [item for item in existing.replace(",", ";").split(";") if item]
            reaction.annotation["hx308.candidate_gene_ids"] = sorted(set(existing) | set(candidate_only))
    return {
        "ledger_rows_with_adopted_final_gpr": adopted_rows,
        "ledger_rows_with_proposed_rule_not_adopted": superseded_rows,
        "materialized_reactions_with_candidate_annotations": len(candidate_by_reaction),
    }


def read_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current = ""
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            current = line[1:].split()[0]
            sequences[current] = []
        elif current:
            sequences[current].append(line.strip())
    return {key: "".join(value) for key, value in sequences.items()}


def protein_mw(sequence: str) -> float | None:
    # Average residue masses (free amino-acid mass minus water), matching the
    # conventional unmodified protein molecular-weight calculation.
    residue_mass = {
        "A": 71.0788, "C": 103.1388, "D": 115.0886, "E": 129.1155,
        "F": 147.1766, "G": 57.0519, "H": 137.1411, "I": 113.1594,
        "K": 128.1741, "L": 113.1594, "M": 131.1926, "N": 114.1038,
        "P": 97.1167, "Q": 128.1307, "R": 156.1875, "S": 87.0782,
        "T": 101.1051, "V": 99.1326, "W": 186.2132, "Y": 163.1760,
    }
    sequence = sequence.upper()
    if not sequence or any(residue not in residue_mass for residue in sequence):
        return None
    return sum(residue_mass[residue] for residue in sequence) + 18.0153


def _gpr_role(rule: str, gene_id: str) -> str:
    from cobra.core.gene import GPR

    parsed = GPR.from_string(rule)
    roles = []
    if " and " in f" {rule} ":
        roles.append("complex_subunit")
    if " or " in f" {rule} ":
        roles.append("isoenzyme")
    if len(parsed.genes) == 1:
        roles.append("single")
    return ";".join(roles) or "single"


def build_enzyme_catalog(
    model: Any,
    *,
    protein_fasta: Path,
    ko_evidence_path: Path,
    kegg_mapping_path: Path,
    localization_path: Path,
    lipid_audit_path: Path,
    metabolic_candidate_universe_path: Path,
) -> list[dict[str, Any]]:
    sequences = read_fasta(protein_fasta)
    ko_rows = read_tsv(ko_evidence_path)
    kos: dict[str, set[str]] = defaultdict(set)
    ko_grade: dict[str, set[str]] = defaultdict(set)
    for row in ko_rows:
        kos[row["gene_id"]].add(row["ko_id"])
        ko_grade[row["gene_id"]].add(row["evidence_status"])
    ec_rows = read_tsv(kegg_mapping_path)
    ecs: dict[str, set[str]] = defaultdict(set)
    for row in ec_rows:
        for ec in row["ec_numbers"].split(";"):
            if ec:
                ecs[row["gene_id"]].add(ec)
    localization = load_localization(localization_path)
    lipid_risks = {}
    if lipid_audit_path.exists():
        for row in read_tsv(lipid_audit_path):
            lipid_risks[row.get("gene_id", "")] = row
    universe = {row["gene_id"]: row for row in read_tsv(metabolic_candidate_universe_path)}
    rows = []
    for gene in sorted(model.genes, key=lambda item: item.id):
        sequence = sequences.get(gene.id, "")
        reaction_ids = sorted(reaction.id for reaction in gene.reactions)
        roles = sorted({_gpr_role(reaction.gene_reaction_rule, gene.id) for reaction in gene.reactions})
        if len(reaction_ids) > 1:
            roles.append("multifunctional")
        grades = []
        sources = []
        unknown_complex = False
        for reaction in gene.reactions:
            grade = reaction.annotation.get("hx308.gpr_evidence_grade", "B_supported")
            if isinstance(grade, list):
                grade = grade[0]
            grades.append(str(grade))
            source = reaction.annotation.get("hx308.union_source_model", reaction.annotation.get("hx308.gpr_source", "core"))
            if isinstance(source, list):
                sources.extend(map(str, source))
            else:
                sources.append(str(source))
            if " and " in f" {reaction.gene_reaction_rule} ":
                unknown_complex = True
        risk_parts = []
        audit = lipid_risks.get(gene.id, {})
        for key in ("gene_model_classification", "classification", "review_status"):
            if audit.get(key):
                risk_parts.append(audit[key])
        if len(sequence) >= 1500:
            risk_parts.append("giant_protein_gene_model_risk")
        if gene.id in {"A1593", "A1117", "A5946"}:
            risk_parts.append("manual_gene_model_correction_not_sequence-validated")
        if gene.id == "A3492":
            risk_parts.append("single_chain_type_I_FAS_giant_multifunctional")
        universe_risk = universe.get(gene.id, {}).get("gene_model_risks", "")
        if universe_risk:
            risk_parts.extend(item for item in universe_risk.split(";") if item)
        mw = protein_mw(sequence)
        blockers = []
        if mw is None:
            blockers.append("MW_unavailable")
        if risk_parts:
            blockers.append("gene_model_risk")
        if unknown_complex:
            blockers.append("unknown_complex_stoichiometry")
        if any(grade not in {"A_curated", "B_supported"} for grade in grades):
            blockers.append("evidence_below_B")
        if any(
            reaction.annotation.get("hx308.enzyme_constraint_status") == "blocked_localization_conflict"
            for reaction in gene.reactions
        ):
            blockers.append("localization_conflict")
        rows.append({
            "gene_id": gene.id,
            "protein_length_aa": len(sequence),
            "molecular_weight_da": f"{mw:.3f}" if mw is not None else "",
            "ko_ids": ";".join(sorted(kos[gene.id])),
            "ec_numbers": ";".join(sorted(ecs[gene.id])),
            "predicted_compartment": localization.get(gene.id, {}).get("wolf_primary_compartment", ""),
            "reaction_ids": ";".join(reaction_ids),
            "reaction_count": len(reaction_ids),
            "gpr_roles": ";".join(sorted(set(roles))),
            "complex_stoichiometry_known": "no" if unknown_complex else "not_applicable",
            "gene_model_risk": ";".join(sorted(set(risk_parts))) or "none_identified",
            "evidence_grade": "A_curated" if grades and all(grade == "A_curated" for grade in grades) else "B_supported",
            "evidence_sources": ";".join(sorted(set(sources) | ko_grade[gene.id])),
            "enzyme_constraint_ready": "yes" if not blockers else "no",
            "constraint_blocker": ";".join(blockers),
        })
    return rows


def _high_recall_leaf_mappings(rows: list[dict[str, str]]) -> tuple[dict[str, list[str]], set[str]]:
    mappings: dict[str, set[str]] = defaultdict(set)
    reaction_level: set[str] = set()
    for row in rows:
        gene = row.get("hx_gene_id", "")
        if not gene or gene == "A6800":
            continue
        if row.get("template_leaf_id"):
            mappings[row["template_leaf_id"]].add(gene)
        elif row.get("mapping_basis", "").startswith(("HX_KO_to_", "manual_lipid")):
            reaction_level.add(gene)
    return {leaf: sorted(genes) for leaf, genes in mappings.items()}, reaction_level


def map_template_rule_high_recall(
    template: dict[str, str],
    candidate_rows: list[dict[str, str]],
) -> tuple[str, str, set[str], str]:
    """Map template AST at conventional draft confidence (sequence evidence=2)."""
    from cobra.core.gene import GPR

    rule = template["template_gpr"].strip()
    mappings, reaction_level = _high_recall_leaf_mappings(candidate_rows)
    all_candidates = set(reaction_level) | {gene for genes in mappings.values() for gene in genes}
    if not rule:
        if reaction_level:
            return " or ".join(sorted(reaction_level)), "reaction_level_KO_EC_OR", all_candidates, ""
        return "", "no_template_gpr", all_candidates, ""
    try:
        parsed = GPR.from_string(rule)
    except Exception as error:
        return "", "unparseable_template_gpr", all_candidates, str(error)
    rendered, leaves, mapped = _render_mapped_ast(parsed.body, mappings)
    if rendered:
        rendered = rendered[1:-1] if rendered.startswith("(") and rendered.endswith(")") else rendered
        # For single/OR enzyme rules, reaction-level KO/EC candidates are
        # reasonable isoenzymes. They are not injected into an AND complex.
        if " and " not in f" {rendered} " and reaction_level:
            genes = set(GPR.from_string(rendered).genes) | reaction_level
            rendered = " or ".join(sorted(genes))
        return rendered, "complete_template_AST_sequence_2", all_candidates, f"mapped_leaves={mapped}/{leaves}"
    return "", "incomplete_GPR", all_candidates, f"mapped_leaves={mapped}/{leaves};missing template leaf retained as unresolved"


def reconcile_high_recall_cluster_rules(
    members: list[tuple[str, str]],
    template_by_member: dict[tuple[str, str], dict[str, str]],
    candidates_by_member: dict[tuple[str, str], list[dict[str, str]]],
) -> tuple[str, str, set[str], str]:
    from cobra.core.gene import GPR

    complete = []
    candidates: set[str] = set()
    notes = []
    for member in members:
        template = template_by_member.get(member)
        if template is None:
            continue
        rule, status, genes, note = map_template_rule_high_recall(template, candidates_by_member[member])
        candidates.update(genes)
        notes.append(f"{member[0]}:{member[1]}:{status}:{note}")
        if rule:
            complete.append(canonical_gpr(rule))
    if not complete:
        return "", "incomplete_GPR", candidates, ";".join(notes)
    unique = sorted(set(complete))
    if len(unique) == 1:
        return unique[0], "complete_GPR", candidates, ";".join(notes)
    # Different complete enzyme systems are alternative implementations of
    # the same crosswalked chemistry in a high-recall draft.
    combined = " or ".join(f"({rule})" if " and " in f" {rule} " else rule for rule in unique)
    return canonical_gpr(combined), "alternative_template_systems_OR", candidates, ";".join(notes)


HIGH_RECALL_COMPLETE_STATES = {
    "complete_GPR",
    "partial_GPR_complete_branch_plus_missing_branches",
    "reaction_annotation_draft_no_template_GPR",
    "manual_lipid_complete",
}


def reconcile_authoritative_high_recall_rules(
    rows: list[dict[str, str]],
) -> tuple[str, str, set[str], str, str, str]:
    """Reconcile precomputed high-recall template rules for one chemistry cluster.

    The ledger is authoritative for draft GPR generation.  Distinct complete
    enzyme systems are alternatives for the same crosswalked chemistry and are
    joined by OR; AND clauses remain parenthesized.  An incomplete complex never
    contributes a partial or fabricated rule.
    """
    from cobra.core.gene import GPR

    manual = [row for row in rows if row.get("manual_lipid_override") == "true" and row.get("draft_gpr")]
    eligible = manual or [
        row for row in rows
        if row.get("gpr_completeness") in HIGH_RECALL_COMPLETE_STATES and row.get("draft_gpr")
    ]
    canonical: list[str] = []
    genes: set[str] = set()
    for row in eligible:
        try:
            rule = canonical_gpr(row["draft_gpr"])
        except Exception:
            continue
        if rule:
            canonical.append(rule)
            genes.update(GPR.from_string(rule).genes)
    unique = sorted(set(canonical))
    if not unique:
        status = "incomplete_GPR" if any(row.get("gpr_completeness") == "incomplete_GPR" for row in rows) else "unresolved_GPR"
        confidence = max((row.get("confidence", "0") for row in rows), key=lambda value: int(value or 0), default="0")
        review = ";".join(sorted({row.get("review_status", "") for row in rows if row.get("review_status")}))
        return "", status, genes, confidence, review, "no complete authoritative draft branch"
    if len(unique) == 1:
        combined = unique[0]
        status = "manual_lipid_complete" if manual else "complete_or_supported_branch_GPR"
    else:
        combined = canonical_gpr(" or ".join(f"({rule})" if " and " in f" {rule} " else rule for rule in unique))
        status = "alternative_template_systems_OR"
    confidence = max((row.get("confidence", "0") for row in eligible), key=lambda value: int(value or 0), default="0")
    review = ";".join(sorted({row.get("review_status", "") for row in eligible if row.get("review_status")}))
    return combined, status, genes, confidence, review, f"authoritative_template_rules={len(unique)}"


def merge_full_draft_alternative_gpr(reaction: Any, draft_rule: str) -> bool:
    """Add a same-chemistry high-recall enzyme system as an OR alternative."""
    if not draft_rule:
        return False
    existing = reaction.gene_reaction_rule
    if not existing:
        reaction.gene_reaction_rule = draft_rule
        return True
    existing_canonical = canonical_gpr(existing)
    draft_canonical = canonical_gpr(draft_rule)
    if existing_canonical == draft_canonical:
        return False
    reaction.annotation.setdefault("hx308.high_confidence_subset_gpr", existing_canonical)
    reaction.annotation["hx308.high_recall_alternative_gpr"] = draft_canonical
    reaction.gene_reaction_rule = canonical_gpr(f"({existing_canonical}) or ({draft_canonical})")
    return True


def _import_draft_reaction(
    model: Any,
    source: SourceReaction,
    *,
    cluster_id: str,
    gpr: str,
) -> tuple[Any | None, str, bool, str]:
    """Import parseable source chemistry; disable unresolved chemistry rather than discard it."""
    from cobra import Metabolite, Reaction

    if source.reaction is None:
        return None, source.parse_status, False, source.parse_note
    mapped: dict[Any, float] = {}
    problems = []
    prefix = "ics" if source.model_id == "iCS1079" else "icy"
    for metabolite, coefficient in source.reaction.metabolites.items():
        base, compartment = normalize_metabolite_id(metabolite.id)
        if not base or not compartment:
            return None, "invalid_metabolite_identifier", False, metabolite.id
        canonical_id = f"{base}[{compartment}]"
        target = model.metabolites.get_by_id(canonical_id) if canonical_id in model.metabolites else None
        conflict = target is not None and (
            (target.formula and metabolite.formula and target.formula != metabolite.formula)
            or (target.charge is not None and metabolite.charge is not None and target.charge != metabolite.charge)
        )
        if conflict:
            source_id = f"{prefix}_{base}[{compartment}]"
            target = model.metabolites.get_by_id(source_id) if source_id in model.metabolites else Metabolite(
                source_id, name=metabolite.name, formula=metabolite.formula,
                charge=metabolite.charge, compartment=compartment,
            )
            problems.append(f"identity_conflict:{canonical_id}->{source_id}")
        elif target is None:
            target = Metabolite(
                canonical_id, name=metabolite.name, formula=metabolite.formula,
                charge=metabolite.charge, compartment=compartment,
            )
            if not metabolite.formula or metabolite.charge is None:
                problems.append(f"missing_formula_or_charge:{canonical_id}")
        mapped[target] = coefficient
    reaction_id, collision = _safe_reaction_id(model, source)
    reaction = Reaction(reaction_id, name=source.reaction.name)
    reaction.add_metabolites(mapped)
    imbalance = reaction.check_mass_balance() if not reaction.boundary else {}
    if imbalance:
        problems.append("mass_or_charge_unbalanced:" + json.dumps(imbalance, sort_keys=True))
    active = not problems
    reaction.lower_bound = source.reaction.lower_bound if active else 0.0
    reaction.upper_bound = source.reaction.upper_bound if active else 0.0
    if active:
        reaction.gene_reaction_rule = gpr
    elif gpr:
        from cobra.core.gene import GPR
        reaction.annotation["hx308.candidate_gene_ids"] = sorted(GPR.from_string(gpr).genes)
        reaction.annotation["hx308.formal_gpr_state"] = "disabled_candidate_only"
    reaction.annotation.update({
        "hx308.union_source_model": source.model_id,
        "hx308.union_source_reaction_id": source.reaction_id,
        "hx308.union_cluster_id": cluster_id,
        "hx308.confidence_score": "2" if active else "1",
        "hx308.review_status": "draft_sequence_supported" if active else "repair_required",
        "hx308.simulation_active": str(active).lower(),
        "hx308.chemistry_status": "balanced_parseable" if active else "disabled_repair_required",
    })
    model.add_reactions([reaction])
    return reaction, "balanced_parseable" if active else "disabled_repair_required", active, ";".join([collision, *problems])


def add_external_kegg_high_recall(
    model: Any,
    *,
    chemistry_audit_path: Path,
    modelseed_directory: Path,
) -> tuple[list[dict[str, Any]], int]:
    """Add all 482 balanced ModelSEED chemistries with KO/EC candidate OR rules."""
    from cobra import Metabolite, Reaction

    compounds = _load_modelseed_compounds(modelseed_directory)
    audit = read_tsv(chemistry_audit_path)
    existing = {_stoichiometry_signature(reaction.metabolites): reaction.id for reaction in model.reactions}
    rows = []
    added = 0
    for source in audit:
        if source["chemistry_state"] != "A_balanced_database_chemistry_candidate":
            continue
        stoichiometry: dict[Any, float] = defaultdict(float)
        problems = []
        for coefficient, cpd_id, _index, name in _parse_modelseed_stoichiometry(source["selected_stoichiometry"]):
            compound = compounds.get(cpd_id)
            if compound is None or not compound.get("formula") or compound.get("charge") in {"", "null"}:
                problems.append(f"missing_compound:{cpd_id}")
                continue
            identifier = f"ms_{cpd_id}[c]"
            metabolite = model.metabolites.get_by_id(identifier) if identifier in model.metabolites else Metabolite(
                identifier, name=compound.get("name") or name, formula=compound["formula"],
                charge=int(float(compound["charge"])), compartment="c",
            )
            metabolite.annotation["seed.compound"] = cpd_id
            stoichiometry[metabolite] += coefficient
        genes = sorted(set(source["gene_ids"].split(";")) - {"", "A6800"})
        gpr = " or ".join(genes)
        entry = {
            "entry_id": f"EXT_DRAFT_{source['kegg_reaction_id']}",
            "source_scope": "three_reference_external_ModelSEED",
            "reaction_cluster_id": "",
            "model_reaction_id": "",
            "source_model": "ModelSEED_v1.1.2",
            "source_reaction_id": source["selected_modelseed_reaction_id"],
            "confidence_score": "2",
            "evidence_basis": f"KO_EC_sequence_annotation:{source['ko_ids']}",
            "review_status": "draft_sequence_supported_not_curated",
            "simulation_active": "true",
            "chemistry_status": "balanced_database_chemistry",
            "gpr_status": "candidate_isoenzyme_OR" if gpr else "incomplete_GPR",
            "final_gpr": gpr,
            "candidate_gene_ids": ";".join(genes),
            "notes": "",
        }
        if problems:
            entry.update({"simulation_active": "false", "chemistry_status": "disabled_repair_required", "notes": ";".join(problems)})
            rows.append(entry)
            continue
        probe = Reaction("probe")
        probe.add_metabolites(stoichiometry)
        imbalance = probe.check_mass_balance()
        signature = _stoichiometry_signature(stoichiometry)
        if imbalance:
            entry.update({"simulation_active": "false", "chemistry_status": "disabled_repair_required", "notes": json.dumps(imbalance, sort_keys=True)})
            rows.append(entry)
            continue
        if signature in existing:
            entry.update({"model_reaction_id": existing[signature], "review_status": "duplicate_existing_chemistry", "notes": f"duplicate_of={existing[signature]}"})
            rows.append(entry)
            continue
        reaction_id = f"DRAFT_{source['kegg_reaction_id']}"
        reaction = Reaction(reaction_id, name=source["selected_modelseed_name"])
        reaction.add_metabolites(stoichiometry)
        reversible = source["selected_reversibility"]
        reaction.lower_bound = -1000.0 if reversible in {"=", "<", "?"} else 0.0
        reaction.upper_bound = 1000.0 if reversible in {"=", ">", "?"} else 0.0
        reaction.gene_reaction_rule = gpr
        reaction.annotation.update({
            "kegg.reaction": source["kegg_reaction_id"],
            "seed.reaction": source["selected_modelseed_reaction_id"],
            "hx308.confidence_score": "2",
            "hx308.review_status": "draft_sequence_supported_not_curated",
            "hx308.simulation_active": "true",
            "hx308.union_source_model": "ModelSEED_high_recall_draft",
        })
        model.add_reactions([reaction])
        existing[signature] = reaction_id
        entry["model_reaction_id"] = reaction_id
        rows.append(entry)
        added += 1
    return rows, added


def merge_conventional_external_draft(
    model: Any,
    *,
    patch_model_path: Path,
    reaction_ledger_path: Path,
    summary_path: Path,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Merge the authoritative 981-reaction conventional external draft.

    The patch already encodes compound-identity conflicts and incomplete
    complex logic as zero-bound reactions.  Its 981-row ledger is the source of
    truth, including reactions that cannot yet be represented in SBML.
    """
    import cobra

    patch = cobra.io.read_sbml_model(patch_model_path)
    demote_disabled_formal_gprs(patch)
    collisions = sorted(set(reaction.id for reaction in model.reactions) & set(reaction.id for reaction in patch.reactions))
    if collisions:
        raise ValueError(f"Unexpected conventional external reaction ID collisions: {collisions[:10]}")
    model.add_reactions([reaction.copy() for reaction in patch.reactions])
    source_rows = read_tsv(reaction_ledger_path)
    output = []
    for source in source_rows:
        state = source["chemistry_input_state"]
        if state.startswith("A_"):
            scope = "external_ModelSEED_balanced_high_recall"
        elif state.startswith("B_"):
            scope = "external_Rhea_high_recall"
        else:
            scope = "external_chemistry_unresolved_high_recall"
        simulation_active = source["simulation_active"] == "true"
        if source["model_reaction_id"] and source["model_reaction_id"] in model.reactions:
            merged_reaction = model.reactions.get_by_id(source["model_reaction_id"])
            merged_reaction.annotation["hx308.union_source_model"] = source["chemistry_source"] or "conventional_external_draft"
            merged_reaction.annotation["hx308.union_source_reaction_id"] = source["database_reaction_ids"] or source["kegg_reaction_id"]
        output.append({
            "entry_id": f"EXT_DRAFT_{source['kegg_reaction_id']}",
            "source_scope": scope,
            "reaction_cluster_id": "",
            "model_reaction_id": source["model_reaction_id"],
            "source_model": source["chemistry_source"],
            "source_reaction_id": source["database_reaction_ids"] or source["kegg_reaction_id"],
            "confidence_score": source["confidence_0_4"],
            "evidence_basis": source["evidence_refs"],
            "review_status": source["review_status"],
            "simulation_active": source["simulation_active"],
            "chemistry_status": f"{source['mass_balance_status']};{source['charge_balance_status']}",
            "gpr_status": source["gpr_status"] if simulation_active else "candidate_genes_boolean_unresolved",
            "proposed_gpr": source["proposed_gpr"],
            "final_gpr": "",
            "candidate_gene_ids": source["candidate_gene_ids"],
            "notes": ";".join(filter(None, [source["reason"], f"duplicate_of={source['duplicate_of']}" if source["duplicate_of"] else ""])),
        })
    audit = json.loads(summary_path.read_text(encoding="utf-8"))
    if len(output) != audit["ledger_reactions"] or len(patch.reactions) != audit["sbml_patch_reactions"]:
        raise ValueError("Conventional external draft summary does not match its ledgers/model")
    audit = {
        **audit,
        "patch_path": patch_model_path.as_posix(),
        "patch_sha256": sha256_file(patch_model_path),
        "reaction_ledger_path": reaction_ledger_path.as_posix(),
        "reaction_ledger_sha256": sha256_file(reaction_ledger_path),
    }
    return output, audit


def apply_enzyme_fallback_increment(
    model: Any,
    ledger: list[dict[str, Any]],
    *,
    gpr_patch_path: Path,
    ec_reaction_evidence_path: Path,
    summary_path: Path,
) -> dict[str, Any]:
    """Apply confidence-2 isoenzyme increments and retain new ML candidates."""
    from cobra.core.gene import GPR

    patch_rows = read_tsv(gpr_patch_path)
    ledger_by_reaction = {row["model_reaction_id"]: row for row in ledger if row["model_reaction_id"]}
    active_increment_reactions = 0
    disabled_candidate_reactions = 0
    active_increment_genes: set[str] = set()
    disabled_candidate_genes: set[str] = set()
    for row in patch_rows:
        reaction = model.reactions.get_by_id(row["model_reaction_id"])
        if canonical_gpr(reaction.gene_reaction_rule) != canonical_gpr(row["existing_gpr"]):
            raise ValueError(f"Enzyme fallback patch precondition mismatch for {reaction.id}")
        target = ledger_by_reaction[reaction.id]
        model_active = str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
        patch_active = row["simulation_active"] == "true"
        ledger_active = target["simulation_active"] == "true"
        incomplete_complex = "incomplete" in target["gpr_status"].lower()
        active = model_active and patch_active and ledger_active and not incomplete_complex
        proposed_genes = sorted(GPR.from_string(row["proposed_gpr"]).genes)
        additions = " or ".join(filter(None, row["additional_gene_ids"].split(";")))
        additional_genes = set(filter(None, row["additional_gene_ids"].split(";")))
        expected_rule = canonical_gpr(
            f"({row['existing_gpr']}) or ({additions})" if row["existing_gpr"] else additions
        )
        if not gpr_logically_equivalent(row["proposed_gpr"], expected_rule):
            raise ValueError(f"Enzyme fallback proposed rule is not an OR-only increment for {reaction.id}")
        if active:
            reaction.gene_reaction_rule = row["proposed_gpr"]
            active_increment_reactions += 1
            active_increment_genes.update(additional_genes)
        else:
            existing_candidates = reaction.annotation.get("hx308.candidate_gene_ids", [])
            if isinstance(existing_candidates, str):
                existing_candidates = [item for item in existing_candidates.replace(",", ";").split(";") if item]
            reaction.annotation["hx308.candidate_gene_ids"] = sorted(set(existing_candidates) | set(proposed_genes))
            reaction.annotation["hx308.formal_gpr_state"] = "disabled_candidate_only"
            disabled_candidate_reactions += 1
            disabled_candidate_genes.update(proposed_genes)
        reaction.annotation["hx308.confidence_score"] = row["confidence_0_4"]
        reaction.annotation["hx308.enzyme_function_increment_source"] = "DeepECtransformer_official_SwissProt_homology_fallback"
        if active:
            reaction.annotation["hx308.review_status"] = row["review_status"]
        else:
            reaction.annotation["hx308.enzyme_function_fallback_review_status"] = row["review_status"]
        target["proposed_gpr"] = row["proposed_gpr"]
        target["final_gpr"] = ""
        prior_candidates = set(filter(None, target["candidate_gene_ids"].split(";")))
        target["candidate_gene_ids"] = ";".join(sorted(prior_candidates | set(proposed_genes)))
        target["gpr_status"] = (
            f"{target['gpr_status']}+confidence2_enzyme_fallback_isoenzyme_increment"
            if active else "candidate_genes_boolean_unresolved+confidence2_enzyme_fallback"
        )
        if active:
            target["review_status"] = row["review_status"]
        target["notes"] = ";".join(filter(None, [
            target["notes"], row["reason"],
            f"enzyme_fallback_review={row['review_status']}" if not active else "",
        ]))
        if reaction.id == "HXDRAFT_R00515_m" and "A1181" in proposed_genes:
            reaction.annotation["hx308.localization_review"] = "A1181_predicted_cytosol_vs_mitochondrial_reaction_provisional"
            reaction.annotation["hx308.enzyme_constraint_status"] = "blocked_localization_conflict"

    evidence = [
        row for row in read_tsv(ec_reaction_evidence_path)
        if row["reaction_scope"] == "new_reference_external_Rhea_KEGG_candidate"
    ]
    evidence_by_reaction: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in evidence:
        evidence_by_reaction[row["kegg_reaction_id"]].append(row)
    for reaction_id, rows in sorted(evidence_by_reaction.items()):
        genes = sorted({row["gene_id"] for row in rows})
        confidence = str(max(int(row["confidence_0_4"]) for row in rows))
        ledger.append({
            "entry_id": f"EXT_ML_CANDIDATE_{reaction_id}",
            "source_scope": "external_DeepEC_new_reaction_candidate",
            "reaction_cluster_id": "", "model_reaction_id": "",
            "source_model": "Rhea_EC_cross_reference",
            "source_reaction_id": reaction_id,
            "confidence_score": confidence,
            "evidence_basis": ";".join(sorted({f"{row['gene_id']}:EC{row['predicted_ec']}:{row['prediction_score']}" for row in rows})),
            "review_status": "candidate_chemistry_and_identity_review_required",
            "simulation_active": "false",
            "chemistry_status": "Rhea_EC_cross_reference_not_materialized",
            "gpr_status": "candidate_only_no_GPR_mutation",
            "proposed_gpr": "", "final_gpr": "", "candidate_gene_ids": ";".join(genes),
            "notes": ";".join(sorted({row["reason"] for row in rows})),
        })
    audit = json.loads(summary_path.read_text(encoding="utf-8"))
    audit.update({
        "gpr_patch_path": gpr_patch_path.as_posix(),
        "gpr_patch_sha256": sha256_file(gpr_patch_path),
        "ec_reaction_evidence_path": ec_reaction_evidence_path.as_posix(),
        "ec_reaction_evidence_sha256": sha256_file(ec_reaction_evidence_path),
        "new_candidate_ledger_entries": len(evidence_by_reaction),
        "formal_active_reactions_with_gpr_increment": active_increment_reactions,
        "formal_active_increment_genes": len(active_increment_genes),
        "disabled_reactions_retained_candidate_only": disabled_candidate_reactions,
        "disabled_candidate_genes": len(disabled_candidate_genes),
    })
    return audit


def build_conventional_high_recall_draft(
    simulation_model: Any,
    *,
    clusters_path: Path,
    templates_path: Path,
    candidates_path: Path,
    high_recall_gpr_ledger_path: Path,
    ics_path: Path,
    icy_path: Path,
    conventional_external_patch_model_path: Path,
    conventional_external_reaction_ledger_path: Path,
    conventional_external_summary_path: Path,
    enzyme_fallback_gpr_patch_path: Path,
    enzyme_fallback_ec_reaction_evidence_path: Path,
    enzyme_fallback_summary_path: Path,
    output_model_path: Path,
) -> tuple[dict[str, Any], list[dict[str, Any]], Any]:
    """Build a Nature Protocol-style high-recall Stage1 reconstruction."""
    import cobra

    model = simulation_model.copy()
    for reaction in model.reactions:
        reaction.annotation.setdefault("hx308.confidence_score", "3" if reaction.gene_reaction_rule else "1")
        reaction.annotation.setdefault("hx308.review_status", "curated_subset" if reaction.gene_reaction_rule else "draft_chemistry_unresolved_GPR")
        reaction.annotation.setdefault("hx308.simulation_active", "true")
    clusters = read_tsv(clusters_path)
    templates = read_tsv(templates_path)
    candidate_rows = read_tsv(candidates_path)
    authoritative_gpr_rows = read_tsv(high_recall_gpr_ledger_path)
    template_by_member = {(row["template_model"], row["template_reaction_id"]): row for row in templates}
    candidates_by_member: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in candidate_rows:
        candidates_by_member[(row["template_model"], row["template_reaction_id"])].append(row)
    authoritative_by_cluster: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in authoritative_gpr_rows:
        authoritative_by_cluster[row["reaction_cluster_id"]].append(row)
    ics = load_cobra_source(ics_path, "iCS1079")
    icy, icy_audit = load_icy_traceable(icy_path)
    sources = {"iCS1079": ics, "iCY1170_DHA": icy}
    cluster_by_member = _model_reaction_cluster_map(clusters)
    ledger: list[dict[str, Any]] = []
    existing_cluster_ids = {
        str(value)
        for reaction in model.reactions
        for value in _split_annotation_values(reaction.annotation.get("hx308.union_cluster_id"))
    }
    cluster_reaction: dict[str, Any] = {}
    for reaction in model.reactions:
        for cluster_id in _split_annotation_values(reaction.annotation.get("hx308.union_cluster_id")):
            cluster_reaction[cluster_id] = reaction
    existing_signatures: dict[tuple[tuple[str, float], ...], Any] = {}
    for reaction in model.reactions:
        if not reaction.boundary:
            existing_signatures.setdefault(_stoichiometry_signature(reaction.metabolites), reaction)
    unique_reference_added = 0
    unique_reference_duplicate_represented = 0
    # Materialize every parseable reference chemistry.  Curated scaffold and
    # manual lipid GPRs are immutable; authoritative high-recall rules only fill
    # reactions whose strict layer has no rule.
    for cluster in clusters:
        cluster_id = cluster["reaction_cluster_id"]
        members = parse_members(cluster["members"])
        auth_rows = authoritative_by_cluster.get(cluster_id, [])
        rule, gpr_status, genes, confidence, review_status, note = reconcile_authoritative_high_recall_rules(
            auth_rows,
        )
        candidate_genes = set(genes)
        for member in members:
            candidate_genes.update(
                row.get("hx_gene_id", "") for row in candidates_by_member[member]
                if row.get("hx_gene_id") and row.get("hx_gene_id") != "A6800"
            )
        ivs_members = [reaction_id for model_id, reaction_id in members if model_id == "iVS1191"]
        existing_reaction = cluster_reaction.get(cluster_id)
        for reaction_id in ivs_members:
            if reaction_id not in model.reactions:
                continue
            reaction = model.reactions.get_by_id(reaction_id)
            existing_reaction = reaction
            cluster_reaction[cluster_id] = reaction
            reaction.annotation.setdefault("hx308.union_cluster_id", cluster_id)
            cluster_has_manual_lipid = any(row.get("manual_lipid_override") == "true" for row in auth_rows)
            if cluster_has_manual_lipid:
                # A lipid crosswalk cluster can group standalone component
                # chemistry with a manually curated processive Pfa/FAS system.
                # Only the exact manual member may control such a reaction;
                # component-level candidates remain evidence, not OR leaves.
                member_rows = [
                    row for row in auth_rows
                    if row.get("template_model") == "iVS1191"
                    and row.get("template_reaction_id") == reaction_id
                ]
                if reaction_id == "AUR1307":
                    # Standalone MCOATA candidates cannot be inserted into the
                    # processive Pfa/FAS system-level decomposition.
                    member_rows = []
            else:
                member_rows = auth_rows
            member_rule, member_status, _member_genes, member_confidence, member_review, _member_note = (
                reconcile_authoritative_high_recall_rules(member_rows)
            )
            manual_lipid = any(row.get("manual_lipid_override") == "true" for row in member_rows)
            if member_rule and not manual_lipid:
                merge_full_draft_alternative_gpr(reaction, member_rule)
                reaction.annotation.update({
                    "hx308.confidence_score": member_confidence, "hx308.review_status": member_review,
                    "hx308.simulation_active": "true", "hx308.union_cluster_id": cluster_id,
                    "hx308.gpr_completeness": member_status,
                })
            elif not reaction.gene_reaction_rule and member_rule:
                reaction.gene_reaction_rule = member_rule
                reaction.annotation.update({
                    "hx308.confidence_score": member_confidence, "hx308.review_status": member_review,
                    "hx308.simulation_active": "true", "hx308.union_cluster_id": cluster_id,
                    "hx308.gpr_completeness": member_status,
                })
            elif not reaction.gene_reaction_rule:
                reaction.annotation["hx308.incomplete_gpr_candidate_genes"] = sorted(candidate_genes)
                reaction.annotation["hx308.review_status"] = "incomplete_GPR" if gpr_status == "incomplete_GPR" else review_status
                reaction.annotation["hx308.gpr_completeness"] = gpr_status
        if existing_reaction is not None:
            manual_lipid = any(row.get("manual_lipid_override") == "true" for row in auth_rows)
            if rule and not manual_lipid:
                merge_full_draft_alternative_gpr(existing_reaction, rule)
                existing_reaction.annotation.update({
                    "hx308.confidence_score": confidence,
                    "hx308.review_status": review_status,
                    "hx308.gpr_completeness": gpr_status,
                })
            elif not existing_reaction.gene_reaction_rule and rule:
                existing_reaction.gene_reaction_rule = rule
            continue
        if "iVS1191" in cluster["models"].split(";") or cluster_id in existing_cluster_ids:
            continue
        ordered = sorted(
            (member for member in members if member[0] in sources),
            key=lambda member: ({"iCS1079": 0, "iCY1170_DHA": 1}[member[0]], member[1]),
        )
        source = next((sources[mid].get(rid) for mid, rid in ordered if sources[mid].get(rid) is not None), None)
        if source is None:
            continue
        gate_status, _balance, gate_note, mapped_stoichiometry, _new_count = _chemistry_gate(source, model)
        signature = _stoichiometry_signature(mapped_stoichiometry) if mapped_stoichiometry else ()
        if signature and signature in existing_signatures:
            existing = existing_signatures[signature]
            cluster_reaction[cluster_id] = existing
            unique_reference_duplicate_represented += 1
            manual_lipid = any(row.get("manual_lipid_override") == "true" for row in auth_rows)
            if rule and not manual_lipid:
                merge_full_draft_alternative_gpr(existing, rule)
                existing.annotation.update({
                    "hx308.confidence_score": confidence,
                    "hx308.review_status": review_status,
                    "hx308.gpr_completeness": gpr_status,
                })
            elif not existing.gene_reaction_rule and rule:
                existing.gene_reaction_rule = rule
            existing.annotation["hx308.additional_represented_cluster"] = cluster_id
            continue
        reaction, chemistry_status, active, chemistry_note = _import_draft_reaction(
            model, source, cluster_id=cluster_id, gpr=rule,
        )
        if reaction is not None:
            cluster_reaction[cluster_id] = reaction
            unique_reference_added += 1
            if not reaction.boundary:
                existing_signatures.setdefault(_stoichiometry_signature(reaction.metabolites), reaction)
            reaction.annotation.update({
                "hx308.confidence_score": confidence if active else "1",
                "hx308.review_status": review_status if active else "repair_required",
                "hx308.gpr_completeness": gpr_status,
            })
            if not rule:
                reaction.annotation["hx308.incomplete_gpr_candidate_genes"] = sorted(candidate_genes)

    # One output row per authoritative template row guarantees that all 5,474
    # source decisions remain independently auditable after cluster merging.
    for index, row in enumerate(authoritative_gpr_rows, start=1):
        cluster_id = row["reaction_cluster_id"]
        reaction = cluster_reaction.get(cluster_id)
        candidates = row.get("draft_gene_ids", "")
        if row.get("gpr_completeness") == "incomplete_GPR" and not candidates:
            candidates = ";".join(sorted({
                item.get("hx_gene_id", "")
                for item in candidates_by_member[(row["template_model"], row["template_reaction_id"])]
                if item.get("hx_gene_id") and item.get("hx_gene_id") != "A6800"
            }))
        reaction_active = bool(reaction) and str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
        row_rule = row.get("draft_gpr", "")
        if row_rule and not candidates:
            from cobra.core.gene import GPR
            candidates = ";".join(sorted(GPR.from_string(row_rule).genes))
        ledger.append({
            "entry_id": f"TPL_DRAFT_{index:05d}", "source_scope": "three_reference_template_GPR",
            "reaction_cluster_id": cluster_id, "model_reaction_id": reaction.id if reaction else "",
            "source_model": row["template_model"], "source_reaction_id": row["template_reaction_id"],
            "confidence_score": row.get("confidence", "0"), "evidence_basis": row.get("evidence", ""),
            "review_status": row.get("review_status", ""),
            "simulation_active": str(reaction_active).lower(),
            "chemistry_status": str(reaction.annotation.get("hx308.chemistry_status", "reference_scaffold")) if reaction else "not_materialized_unparseable",
            "gpr_status": row.get("gpr_completeness", "") if reaction_active else "candidate_genes_boolean_unresolved",
            "proposed_gpr": row_rule,
            "final_gpr": "",
            "candidate_gene_ids": candidates,
            "notes": ";".join(filter(None, [row.get("notes", ""), f"template_gpr={row.get('template_gpr', '')}", f"model_cluster_rule={reaction.gene_reaction_rule if reaction else ''}"])),
        })
    external_rows, external_audit = merge_conventional_external_draft(
        model,
        patch_model_path=conventional_external_patch_model_path,
        reaction_ledger_path=conventional_external_reaction_ledger_path,
        summary_path=conventional_external_summary_path,
    )
    ledger.extend(external_rows)
    enzyme_fallback_audit = apply_enzyme_fallback_increment(
        model, ledger,
        gpr_patch_path=enzyme_fallback_gpr_patch_path,
        ec_reaction_evidence_path=enzyme_fallback_ec_reaction_evidence_path,
        summary_path=enzyme_fallback_summary_path,
    )
    disabled_formal_gprs_demoted = demote_disabled_formal_gprs(model)
    ledger_synchronization = synchronize_full_draft_ledger(model, ledger)
    candidate_evidence_genes = {
        gene_id
        for row in ledger
        for gene_id in row["candidate_gene_ids"].split(";")
        if gene_id
    }
    formal_model_genes = {gene.id for gene in model.genes}
    model.id = "iHX308_GEM_v0_1_full_reconstruction_draft"
    model.name = "HX-308 conventional high-recall Stage1 reconstruction draft"
    output_model_path.parent.mkdir(parents=True, exist_ok=True)
    cobra.io.write_sbml_model(model, output_model_path)
    summary = {
        "status": "conventional_high_recall_draft_not_curated_release",
        "protocol_policy": "genome annotation + biochemical databases; confidence 0-4; false positives/missing allowed for Stage1 refinement",
        "counts": {
            "reactions": len(model.reactions), "metabolites": len(model.metabolites), "genes": len(model.genes),
            "reactions_with_gpr": sum(bool(reaction.gene_reaction_rule) for reaction in model.reactions),
            "candidate_evidence_genes": len(candidate_evidence_genes),
            "total_formal_or_candidate_evidence_genes": len(formal_model_genes | candidate_evidence_genes),
            "simulation_active_reactions": sum(str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true" for reaction in model.reactions),
            "disabled_repair_reactions": sum(str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false" for reaction in model.reactions),
            "nonzero_default_bound_reactions": sum(reaction.bounds != (0.0, 0.0) for reaction in model.reactions),
            "zero_bound_reactions": sum(reaction.bounds == (0.0, 0.0) for reaction in model.reactions),
            "active_flag_zero_bound_reactions": sum(
                str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
                and reaction.bounds == (0.0, 0.0)
                for reaction in model.reactions
            ),
        },
        "three_model_unique_materialized": unique_reference_added,
        "three_model_unique_duplicate_chemistry_represented_without_copy": unique_reference_duplicate_represented,
        "three_model_clusters_represented_in_model": len(cluster_reaction),
        "external_conventional_candidate_ledger_rows": len(external_rows),
        "external_candidate_ledger_rows": sum(
            row["source_scope"].startswith("external_") for row in ledger
        ),
        "external_SBML_patch_reactions_added": external_audit["sbml_patch_reactions"],
        "external_simulation_active": external_audit["simulation_active_reactions"],
        "external_disabled_total": external_audit["simulation_disabled_reactions"],
        "external_draft_audit": external_audit,
        "enzyme_function_fallback": enzyme_fallback_audit,
        "disabled_formal_gprs_demoted": disabled_formal_gprs_demoted,
        "ledger_synchronization": ledger_synchronization,
        "authoritative_template_gpr_rows": len(authoritative_gpr_rows),
        "authoritative_template_gpr_sha256": sha256_file(high_recall_gpr_ledger_path),
        "confidence_counts": dict(sorted(Counter(str(reaction.annotation.get("hx308.confidence_score", "")) for reaction in model.reactions).items())),
        "review_status_counts": dict(sorted(Counter(str(reaction.annotation.get("hx308.review_status", "")) for reaction in model.reactions).items())),
        "icy_traceable_parser": icy_audit,
        "output_model": {"path": output_model_path.as_posix(), "sha256": sha256_file(output_model_path)},
    }
    return summary, ledger, model
