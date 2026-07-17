"""Classify MEMOTE failures without changing model chemistry or hiding tests.

The classifier is intentionally explicit.  MEMOTE test identifiers are mapped
to a curation domain, a root-cause hypothesis, and the type of evidence needed
to resolve the observation.  The output preserves every parameterized failed
row, because counting only unique test functions would understate biomass and
namespace findings.
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable


@dataclass(frozen=True)
class FailurePolicy:
    category: str
    root_cause: str
    stage1_safe_fix: str
    needs_hx_experiment: str
    needs_chemistry_curation: str
    tool_namespace_not_applicable: str
    priority: str
    recommended_action: str


POLICIES: dict[str, FailurePolicy] = {
    "test_absolute_extreme_coefficient_ratio": FailurePolicy(
        "matrix_conditioning", "Inherited template coefficients span 3.55e9; the smallest term must be traced before rescaling.",
        "conditional", "no", "yes", "no", "P2", "Trace the 1.023e-08 coefficient to its source and rescale only if units and mass basis remain unchanged.",
    ),
    "test_biomass_consistency": FailurePolicy(
        "biomass", "The inherited hierarchical biomass pseudo-reactions include pooled species without formulae and several non-unit mass sums.",
        "conditional", "yes", "yes", "partial", "P1", "Replace the provisional iVS biomass with an HX composition-backed hierarchical biomass and document the normalization basis.",
    ),
    "test_biomass_default_production": FailurePolicy(
        "medium_and_biomass", "The Stage1 candidate intentionally closes every nutrient uptake by default, so biomass objectives have zero flux.",
        "yes", "no", "no", "no", "P0", "Set one documented, bounded HX growth medium as the SBML default; retain the other media as explicit task conditions.",
    ),
    "test_biomass_precursors_default_production": FailurePolicy(
        "medium_and_biomass", "Closed default uptake prevents production of every biomass precursor; this is a medium configuration result, not evidence of 100% pathway absence.",
        "yes", "no", "conditional", "no", "P0", "Rerun after applying a bounded HX medium, then curate only the precursors that remain blocked.",
    ),
    "test_biomass_precursors_open_production": FailurePolicy(
        "biomass", "The inherited protein pseudo-reaction consumes charged tRNAs that remain blocked even in complete medium.",
        "no", "yes", "yes", "partial", "P1", "Review the tRNA-charging network and protein biomass representation; do not add direct precursor drains.",
    ),
    "test_direct_metabolites_in_biomass": FailurePolicy(
        "tool_runtime_and_medium", "The closed default medium makes optimization infeasible; MEMOTE 0.17.0 then passes a dict to pytest.skip and reports a TypeError as failure.",
        "yes", "no", "no", "yes", "P0", "Configure a bounded default medium and rerun; separately record the MEMOTE 0.17.0 pytest.skip compatibility defect.",
    ),
    "test_essential_precursors_not_in_biomass": FailurePolicy(
        "biomass", "MEMOTE treats every hierarchical biomass sub-reaction as a complete BOF; the aggregate iVS biomass also uses pooled pseudo-metabolites.",
        "no", "yes", "yes", "partial", "P1", "Curate a single HX biomass objective plus clearly typed sub-reactions and validate all required monomer/cofactor content.",
    ),
    "test_gam_in_biomass": FailurePolicy(
        "biomass", "Only one inherited protein/biomass-like reaction carries GAM; MEMOTE requires GAM in every reaction detected as biomass, including helper reactions.",
        "no", "yes", "yes", "partial", "P1", "Estimate HX GAM and place it once in the true biomass objective; do not duplicate GAM merely to satisfy helper-reaction tests.",
    ),
    "test_fast_growth_default": FailurePolicy(
        "tool_assertion", "MEMOTE 0.17.0 describes growth below 2.81 h-1 as expected but asserts the opposite boolean, so normal slow/no growth is reported failed.",
        "no", "no", "no", "yes", "P3", "Retain the raw result, verify growth with a project task, and compare with a corrected MEMOTE implementation; do not alter bounds for this row.",
    ),
    "test_blocked_reactions": FailurePolicy(
        "network_topology", "The inherited scaffold contains 332 universally blocked reactions.",
        "no", "conditional", "yes", "no", "P1", "Classify each blocked reaction as medium-dependent, missing transport, missing chemistry, or unsupported template content before editing.",
    ),
    "test_find_deadends": FailurePolicy(
        "network_topology", "The inherited scaffold contains 113 metabolites that are not consumed.",
        "no", "conditional", "yes", "no", "P2", "Trace dead ends pathway-by-pathway and prioritize biomass, lipid, redox, and transport-connected metabolites.",
    ),
    "test_find_orphans": FailurePolicy(
        "network_topology", "The inherited scaffold contains 101 metabolites that are not produced.",
        "no", "conditional", "yes", "no", "P2", "Curate upstream chemistry/transport or remove unsupported isolated template reactions with provenance.",
    ),
    "test_find_metabolites_not_consumed_with_open_bounds": FailurePolicy(
        "network_topology", "Even complete medium leaves 484 metabolites unconsumable in the inherited network.",
        "no", "conditional", "yes", "no", "P2", "Audit reaction direction, compartment links, sinks, and unsupported metabolites; never add blanket drains.",
    ),
    "test_find_metabolites_not_produced_with_open_bounds": FailurePolicy(
        "network_topology", "Even complete medium leaves 458 metabolites unproducible in the inherited network.",
        "no", "conditional", "yes", "no", "P2", "Audit missing reactions, directionality, compartment links, and medium assumptions with pathway evidence.",
    ),
    "test_find_stoichiometrically_balanced_cycles": FailurePolicy(
        "thermodynamic_consistency", "The inherited scaffold has 168 reactions in stoichiometrically balanced cycles.",
        "no", "conditional", "yes", "no", "P1", "Resolve cycle directionality and transport energetics using Rhea/MetaCyc evidence before accepting flux predictions.",
    ),
    "test_find_reactions_unbounded_flux_default_condition": FailurePolicy(
        "medium_and_thermodynamics", "With all uptake closed the candidate objective is infeasible, and MEMOTE assigns metric 1.0; the iVS baseline also has 24.88% unbounded nonblocked reactions.",
        "yes", "no", "yes", "partial", "P0", "Apply a bounded HX default medium, rerun, then curate any remaining unbounded cycles and missing thermodynamic constraints.",
    ),
    "test_find_reactions_with_identical_genes": FailurePolicy(
        "gpr_and_duplicates", "Many reactions share identical GPRs; this can reflect multifunctional enzymes or duplicated chemistry rather than an error.",
        "no", "no", "yes", "partial", "P2", "Review groups for true duplicate chemistry while preserving legitimate promiscuity and pathway series.",
    ),
    "test_find_reactions_with_partially_identical_annotations": FailurePolicy(
        "reaction_annotations", "Overlapping external reaction annotations identify candidate duplicates but do not prove stoichiometric identity.",
        "no", "no", "yes", "partial", "P2", "Compare compartment, protonation, stoichiometry, direction, and evidence before merging any reactions.",
    ),
    "test_find_unique_metabolites": FailurePolicy(
        "identifier_convention", "MEMOTE cannot collapse the inherited bracketed/custom metabolite IDs across compartments, so it labels all 1,657 as unique.",
        "no", "no", "conditional", "yes", "P3", "Use exact chemical cross-references for identity checks; do not rename stable model IDs solely to satisfy this heuristic.",
    ),
    "test_find_medium_metabolites": FailurePolicy(
        "tool_runtime", "MEMOTE 0.17.0 divides an integer by a list returned by its own external-metabolite helper and raises TypeError.",
        "no", "no", "no", "yes", "P3", "Use the project medium audit as authoritative and record this MEMOTE/Cobra compatibility defect.",
    ),
    "test_gene_product_annotation_presence": FailurePolicy(
        "gene_annotations", "All 202 accepted HX genes lack an SBML annotation mapping after template genes were removed.",
        "yes", "no", "no", "no", "P0", "Add SBO:0000243 plus evidence-backed HX locus/KO/EC cross-references; never attach the accession of a homolog as if it were HX.",
    ),
    "test_gene_product_annotation_overview": FailurePolicy(
        "gene_annotations", "The MEMOTE database panel is empty for HX genes; several requested namespaces are organism-specific or obsolete.",
        "conditional", "no", "no", "partial", "P2", "Populate only exact HX external identifiers and report non-applicable namespaces separately.",
    ),
    "test_gene_product_annotation_wrong_ids": FailurePolicy(
        "gene_annotations", "MEMOTE calls complete absence a conformity failure, although no malformed identifier is present.",
        "conditional", "no", "no", "yes", "P3", "Validate the format of exact identifiers when available; do not fabricate an entry to make an absence-based test pass.",
    ),
    "test_gene_protein_reaction_rule_presence": FailurePolicy(
        "gpr_coverage", "Template GPRs were deliberately removed; 1,392 reactions remain without an accepted HX GPR instead of inheriting unsupported T66 genes.",
        "no", "conditional", "yes", "no", "P0", "Expand HX GPRs only through accepted orthology, KO/domain, localization, and manual lipid evidence.",
    ),
    "test_transport_reaction_gpr_presence": FailurePolicy(
        "transport_gpr", "After rejecting template genes, 361 transport reactions lack an HX transporter GPR.",
        "no", "conditional", "yes", "no", "P1", "Combine TCDB/sequence/topology/localization evidence and substrate class; do not assign broad transporters by name alone.",
    ),
    "test_metabolite_annotation_overview": FailurePolicy(
        "metabolite_annotations", "The inherited scaffold has incomplete per-database chemical cross-references.",
        "conditional", "no", "yes", "partial", "P2", "Add only exact structure/compound mappings after charge, formula, protonation, and compartment-independent identity checks.",
    ),
    "test_metabolite_annotation_wrong_ids": FailurePolicy(
        "metabolite_annotations", "The reported PubChem/Reactome conformity failures are caused by absent annotations, not malformed identifiers.",
        "conditional", "no", "no", "yes", "P3", "Distinguish missing optional namespaces from malformed present identifiers; populate only exact mappings.",
    ),
    "test_metabolite_id_namespace_consistency": FailurePolicy(
        "identifier_convention", "MEMOTE selects PubChem as a putative namespace although no PubChem annotations exist, then penalizes all custom internal IDs.",
        "no", "no", "no", "yes", "P3", "Keep stable internal IDs and enforce identity through annotations and a project namespace audit.",
    ),
    "test_metabolites_formula_presence": FailurePolicy(
        "metabolite_chemistry", "Nine pooled biomass/pseudo-metabolites have no elemental formula.",
        "no", "yes", "yes", "partial", "P1", "Represent pooled biomass species explicitly as pseudo-metabolites and validate whether formulas are meaningful before assigning any.",
    ),
    "test_reaction_annotation_overview": FailurePolicy(
        "reaction_annotations", "The inherited scaffold lacks one or more cross-references in each tested reaction namespace.",
        "conditional", "no", "yes", "partial", "P2", "Transfer Rhea/KEGG/MetaCyc/ModelSEED identifiers only after exact stoichiometry, direction, and compartment-neutral chemistry checks.",
    ),
    "test_reaction_annotation_wrong_ids": FailurePolicy(
        "reaction_annotations", "For absent Brenda/Reactome/Rhea/SEED namespaces MEMOTE reports conformity failure even though no malformed ID exists.",
        "conditional", "no", "yes", "yes", "P3", "Populate exact Rhea/SEED mappings where verified and treat optional namespace absence separately from identifier validity.",
    ),
    "test_reaction_charge_balance": FailurePolicy(
        "reaction_chemistry", "One inherited reaction (AUR2032) is charge-unbalanced or contains an undefined charge.",
        "conditional", "no", "yes", "no", "P1", "Resolve metabolite charge/protonation and reaction equation from primary chemistry sources.",
    ),
    "test_reaction_mass_balance": FailurePolicy(
        "reaction_chemistry", "Six inherited reactions are mass-unbalanced or contain metabolites without formulae.",
        "conditional", "no", "yes", "no", "P1", "Curate each equation and pseudo-metabolite boundary explicitly; never balance by adding arbitrary H2O/H+.",
    ),
    "test_metabolic_reaction_specific_sbo_presence": FailurePolicy(
        "sbo_metadata_and_tool_assertion", "One candidate metabolic reaction lacks the expected SBO term, but MEMOTE 0.17.0 also inverts the pass assertion for this test.",
        "yes", "no", "no", "yes", "P1", "Add the correct SBO term to the single missing reaction and verify coverage with an independent local check.",
    ),
    "test_transport_reaction_specific_sbo_presence": FailurePolicy(
        "sbo_metadata_and_tool_assertion", "Three candidate transport reactions lack a recognized transport SBO term, while MEMOTE 0.17.0 inverts the test assertion.",
        "yes", "no", "no", "yes", "P1", "Classify and annotate the three reactions, then verify independently of the inverted MEMOTE assertion.",
    ),
}


SBO_ZERO_MISSING_TESTS = {
    "test_demand_specific_sbo_presence",
    "test_exchange_specific_sbo_presence",
    "test_metabolite_sbo_presence",
    "test_metabolite_specific_sbo_presence",
    "test_reaction_sbo_presence",
    "test_sink_specific_sbo_presence",
}

GENE_ORGANISM_SPECIFIC_NAMESPACES = {"asap", "ccds", "ecogene", "hprd", "ncbigi"}
GENE_POTENTIALLY_APPLICABLE_NAMESPACES = {"kegg.genes", "ncbigene", "ncbiprotein", "refseq", "uniprot"}
OPTIONAL_METABOLITE_NAMESPACES = {"pubchem.compound", "reactome"}
OPTIONAL_REACTION_NAMESPACES = {"brenda", "reactome"}


def read_scorecard(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_json_gz(path: Path) -> dict[str, Any]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def _zero_missing_sbo_policy(test_id: str) -> FailurePolicy:
    return FailurePolicy(
        "tool_assertion", f"The underlying metric reports zero missing SBO annotations, but MEMOTE 0.17.0 {test_id} asserts missing_count == total_count.",
        "no", "no", "no", "yes", "P3", "Preserve the raw failure and verify zero missing annotations with an independent local assertion; do not change a correct model to satisfy the inverted test.",
    )


def _parameterize_policy(test_id: str, parameter: str, policy: FailurePolicy) -> FailurePolicy:
    if test_id in {"test_gene_product_annotation_overview", "test_gene_product_annotation_wrong_ids"}:
        if parameter in GENE_ORGANISM_SPECIFIC_NAMESPACES:
            return FailurePolicy(**{**asdict(policy), "tool_namespace_not_applicable": "yes"})
        if parameter in GENE_POTENTIALLY_APPLICABLE_NAMESPACES:
            return FailurePolicy(**{**asdict(policy), "tool_namespace_not_applicable": "partial"})
    if test_id in {"test_metabolite_annotation_overview", "test_metabolite_annotation_wrong_ids"}:
        if parameter in OPTIONAL_METABOLITE_NAMESPACES:
            return FailurePolicy(**{**asdict(policy), "tool_namespace_not_applicable": "yes"})
    if test_id in {"test_reaction_annotation_overview", "test_reaction_annotation_wrong_ids"}:
        if parameter in OPTIONAL_REACTION_NAMESPACES:
            return FailurePolicy(**{**asdict(policy), "tool_namespace_not_applicable": "yes"})
    return policy


def policy_for(test_id: str, parameter: str) -> FailurePolicy:
    if test_id in SBO_ZERO_MISSING_TESTS:
        return _zero_missing_sbo_policy(test_id)
    try:
        policy = POLICIES[test_id]
    except KeyError as exc:
        raise KeyError(f"No MEMOTE triage policy for {test_id!r}") from exc
    return _parameterize_policy(test_id, parameter, policy)


def classify_failed_rows(
    candidate_rows: Iterable[dict[str, str]],
    baseline_rows: Iterable[dict[str, str]],
) -> list[dict[str, str]]:
    baseline = {
        (row["identifier"], row["parameter"]): row
        for row in baseline_rows
        if row["scope"] == "test"
    }
    classified: list[dict[str, str]] = []
    for row in candidate_rows:
        if row["scope"] != "test" or row["result"] != "failed":
            continue
        test_id, parameter = row["identifier"], row["parameter"]
        prior = baseline.get((test_id, parameter), {})
        policy = policy_for(test_id, parameter)
        classified.append({
            "test_id": test_id,
            "parameter": parameter,
            "title": row["title"],
            "candidate_result": row["result"],
            "candidate_metric": row["metric"],
            "baseline_result": prior.get("result", "missing"),
            "baseline_metric": prior.get("metric", ""),
            "inherited_from_ivs": "yes" if prior.get("result") == "failed" else "no",
            **asdict(policy),
        })
    return classified


def compare_failure_sets(
    candidate_rows: Iterable[dict[str, str]],
    baseline_rows: Iterable[dict[str, str]],
) -> dict[str, Any]:
    def failures(rows: Iterable[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
        return {
            (row["identifier"], row["parameter"]): row
            for row in rows
            if row["scope"] == "test" and row["result"] == "failed"
        }

    candidate = failures(candidate_rows)
    baseline = failures(baseline_rows)
    new_keys = sorted(set(candidate) - set(baseline))
    resolved_keys = sorted(set(baseline) - set(candidate))
    return {
        "baseline_failed_rows": len(baseline),
        "candidate_failed_rows": len(candidate),
        "net_failed_row_change": len(candidate) - len(baseline),
        "candidate_new_failed_rows": len(new_keys),
        "baseline_failed_rows_not_failed_in_candidate": len(resolved_keys),
        "candidate_new_by_test": dict(sorted(Counter(test_id for test_id, _ in new_keys).items())),
        "baseline_not_failed_in_candidate_by_test": dict(sorted(Counter(test_id for test_id, _ in resolved_keys).items())),
        "candidate_new": [{"test_id": test_id, "parameter": parameter} for test_id, parameter in new_keys],
        "baseline_not_failed_in_candidate": [
            {"test_id": test_id, "parameter": parameter} for test_id, parameter in resolved_keys
        ],
        "interpretation": (
            "The two baseline SBO failures that appear resolved are inverted-assertion false passes: the candidate lacks gene SBO, "
            "so MEMOTE reports pytest pass while its numeric metric correctly lowers the score."
        ),
    }


def summarize_rows(rows: list[dict[str, str]]) -> dict[str, Any]:
    unique_tests = sorted({row["test_id"] for row in rows})
    by_test: dict[str, dict[str, Any]] = {}
    for test_id in unique_tests:
        subset = [row for row in rows if row["test_id"] == test_id]
        by_test[test_id] = {
            "failed_rows": len(subset),
            "inherited_rows": sum(row["inherited_from_ivs"] == "yes" for row in subset),
            "candidate_new_rows": sum(row["inherited_from_ivs"] == "no" for row in subset),
            "parameters": [row["parameter"] for row in subset],
            "category": subset[0]["category"],
            "root_cause": subset[0]["root_cause"],
            "stage1_safe_fix": sorted({row["stage1_safe_fix"] for row in subset}),
            "needs_hx_experiment": sorted({row["needs_hx_experiment"] for row in subset}),
            "needs_chemistry_curation": sorted({row["needs_chemistry_curation"] for row in subset}),
            "tool_namespace_not_applicable": sorted({row["tool_namespace_not_applicable"] for row in subset}),
            "priority": subset[0]["priority"],
            "recommended_action": subset[0]["recommended_action"],
        }
    return {
        "failed_rows": len(rows),
        "unique_failed_tests": len(unique_tests),
        "inherited_failed_rows": sum(row["inherited_from_ivs"] == "yes" for row in rows),
        "candidate_new_failed_rows": sum(row["inherited_from_ivs"] == "no" for row in rows),
        "counts_by_category": dict(sorted(Counter(row["category"] for row in rows).items())),
        "counts_by_priority": dict(sorted(Counter(row["priority"] for row in rows).items())),
        "counts_by_stage1_safe_fix": dict(sorted(Counter(row["stage1_safe_fix"] for row in rows).items())),
        "counts_by_hx_experiment": dict(sorted(Counter(row["needs_hx_experiment"] for row in rows).items())),
        "counts_by_chemistry_curation": dict(sorted(Counter(row["needs_chemistry_curation"] for row in rows).items())),
        "counts_by_tool_namespace": dict(sorted(Counter(row["tool_namespace_not_applicable"] for row in rows).items())),
        "tests": by_test,
    }


def _metric_score(metric: Any) -> float:
    if isinstance(metric, dict):
        return sum(1.0 - float(value) for value in metric.values()) / len(metric) if metric else 1.0
    return 1.0 - float(metric)


def score_delta_decomposition(baseline_payload: dict[str, Any], candidate_payload: dict[str, Any]) -> dict[str, Any]:
    """Reproduce MEMOTE's official weighted score and attribute every delta."""
    from memote.suite.reporting import ReportConfiguration

    config = ReportConfiguration.load()
    components: list[dict[str, Any]] = []
    denominator = 0.0
    baseline_numerator = 0.0
    candidate_numerator = 0.0
    for section, card in config["cards"]["scored"]["sections"].items():
        section_weight = float(card.get("weight", 1.0))
        for test_id in card["cases"]:
            test_weight = float(config["weights"].get(test_id, 1.0))
            maximum = section_weight * test_weight
            baseline_score = _metric_score(baseline_payload["tests"][test_id]["metric"])
            candidate_score = _metric_score(candidate_payload["tests"][test_id]["metric"])
            denominator += maximum
            baseline_numerator += baseline_score * maximum
            candidate_numerator += candidate_score * maximum
            components.append({
                "section": section,
                "test_id": test_id,
                "section_weight": section_weight,
                "test_weight": test_weight,
                "baseline_test_score": baseline_score,
                "candidate_test_score": candidate_score,
                "total_score_delta": (candidate_score - baseline_score) * maximum,
            })
    for component in components:
        component["total_score_delta"] /= denominator
    return {
        "denominator": denominator,
        "baseline_numerator": baseline_numerator,
        "candidate_numerator": candidate_numerator,
        "baseline_total_score_recomputed": baseline_numerator / denominator,
        "candidate_total_score_recomputed": candidate_numerator / denominator,
        "total_score_delta": (candidate_numerator - baseline_numerator) / denominator,
        "changed_components": [item for item in components if abs(item["total_score_delta"]) > 1e-15],
    }


def build_gpr_completeness_gap(
    model_card: dict[str, Any],
    multimodel_summary: dict[str, Any],
    ko_consensus_summary: dict[str, Any],
    eggnog_summary: dict[str, Any],
    interpro_summary: dict[str, Any],
    candidate_memote_payload: dict[str, Any],
) -> dict[str, Any]:
    """Describe the accepted core relative to template, candidate, and proteome evidence spaces."""
    candidate_genes = int(model_card["frozen_gene_set"]["accepted_model_gene_count"])
    candidate_gpr_reactions = int(model_card["accepted_gpr_reaction_count"])
    ivs = next(item for item in multimodel_summary["model_audits"] if item["model_id"] == "iVS1191")
    ivs_genes = int(ivs["declared_gene_products_or_note_tokens"])
    ivs_gpr_reactions = int(ivs["reactions_with_gpr"])
    multimodel_candidate_genes = int(multimodel_summary["unique_hx_candidate_genes"])
    full_proteome = int(eggnog_summary["input_proteins"])
    ko_union_genes = int(ko_consensus_summary["genes_with_any_ko"]) + int(
        eggnog_summary["genes_newly_given_a_ko_by_eggnog"]
    )
    gpr_test = candidate_memote_payload["tests"]["test_gene_protein_reaction_rule_presence"]
    transport_test = candidate_memote_payload["tests"]["test_transport_reaction_gpr_presence"]
    missing_nonboundary = len(gpr_test["data"])
    nonboundary_reactions = candidate_gpr_reactions + missing_nonboundary
    transport_without_gpr = len(transport_test["data"])
    # The denominator is recoverable from the result list and metric and is
    # kept explicit because transport counts are not stored in the model card.
    transport_reactions = int(round(transport_without_gpr / float(transport_test["metric"])))
    return {
        "status": "high_confidence_scaffold_mapped_core_not_complete_stage1",
        "interpretation": (
            "The 202 genes and 471 GPR reactions are only the accepted high-confidence core on the iVS chemistry scaffold. "
            "They are not a completeness claim and must not be described as the finished Stage1 reconstruction."
        ),
        "accepted_core": {
            "genes": candidate_genes,
            "gpr_reactions": candidate_gpr_reactions,
            "nonboundary_reactions_with_gpr_fraction": candidate_gpr_reactions / nonboundary_reactions,
            "nonboundary_reactions_without_gpr": missing_nonboundary,
            "transport_reactions_with_gpr": transport_reactions - transport_without_gpr,
            "transport_reactions_without_gpr": transport_without_gpr,
            "transport_reactions_total": transport_reactions,
        },
        "ivs1191_reference": {
            "declared_genes": ivs_genes,
            "gpr_reactions": ivs_gpr_reactions,
            "candidate_gene_fraction_of_ivs_declared": candidate_genes / ivs_genes,
            "candidate_gpr_reaction_fraction_of_ivs_gpr_reactions": candidate_gpr_reactions / ivs_gpr_reactions,
            "warning": "Lower coverage is expected after unsupported T66 template GPRs are cleared; it remains a gap, not a success criterion.",
        },
        "three_model_candidate_space": {
            "unique_hx_candidate_genes": multimodel_candidate_genes,
            "candidate_ledger_rows": int(multimodel_summary["candidate_ledger_rows"]),
            "template_reaction_instances_with_any_hx_candidate": int(multimodel_summary["template_reactions_with_any_hx_candidate"]),
            "reaction_clusters": int(multimodel_summary["reaction_clusters_total"]),
            "candidate_gene_fraction_accepted": candidate_genes / multimodel_candidate_genes,
            "warning": "Candidates are evidence leads, not accepted GPR leaves; reaction-instance counts span three models and are not a denominator for the iVS-only accepted core.",
        },
        "hx_full_evidence_space": {
            "proteins": full_proteome,
            "genes_with_ko_union_consensus_plus_eggnog_new": ko_union_genes,
            "genes_with_eggnog_annotation_record": int(eggnog_summary["queries_with_eggnog_annotation_record"]),
            "proteins_with_any_selected_interpro_match": int(interpro_summary["proteins_with_any_match"]),
            "accepted_gene_fraction_of_full_proteome": candidate_genes / full_proteome,
            "accepted_gene_fraction_relative_to_ko_annotated_space": candidate_genes / ko_union_genes,
            "warning": "These ratios show remaining search scale only; not every protein or KO-annotated gene should enter a metabolic model.",
        },
        "memote_limitation": (
            "MEMOTE's official total score does not include the GPR coverage card. A score increase from SBO/namespace metadata or medium configuration "
            "must never be used to conceal the 1,392 non-boundary and 361 transport reaction GPR gaps."
        ),
    }


TRIAGE_FIELDS = (
    "test_id", "parameter", "title", "candidate_result", "candidate_metric",
    "baseline_result", "baseline_metric", "inherited_from_ivs", "category",
    "root_cause", "stage1_safe_fix", "needs_hx_experiment",
    "needs_chemistry_curation", "tool_namespace_not_applicable", "priority",
    "recommended_action",
)


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TRIAGE_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(payload: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def render_markdown(
    summary: dict[str, Any],
    score_delta: dict[str, Any],
    gpr_gap: dict[str, Any],
    failure_comparison: dict[str, Any],
) -> str:
    changed = sorted(score_delta["changed_components"], key=lambda row: abs(row["total_score_delta"]), reverse=True)
    lines = [
        "# HX-308 Stage1 MEMOTE failure triage",
        "",
        "## Verdict",
        "",
        f"The candidate has **{summary['failed_rows']} failed rows across {summary['unique_failed_tests']} unique tests**, versus "
        f"{failure_comparison['baseline_failed_rows']} rows in iVS1191 (net {failure_comparison['net_failed_row_change']:+d}). "
        f"Of these, {summary['inherited_failed_rows']} rows are inherited, {summary['candidate_new_failed_rows']} are new at the row/parameter level, "
        f"and {failure_comparison['baseline_failed_rows_not_failed_in_candidate']} baseline rows are no longer reported failed. "
        "No failure is waived; tool defects and non-applicable namespace expectations are retained and labeled.",
        "",
        "The 25 new rows comprise 8 biomass-default-production rows, 7 default-medium precursor rows, 9 direct-biomass rows caused by the infeasible-medium/pytest compatibility path, and 1 gene-annotation-presence row. The two apparently resolved rows are `test_gene_sbo_presence` and `test_gene_specific_sbo_presence`; these are **false passes from MEMOTE's inverted SBO assertion**, not genuine improvements.",
        "",
        "The official MEMOTE score decreased from "
        f"{score_delta['baseline_total_score_recomputed']:.12f} to {score_delta['candidate_total_score_recomputed']:.12f} "
        f"(delta {score_delta['total_score_delta']:+.12f}). Only the scored components below changed:",
        "",
        "| contribution to total | section | test | baseline test score | candidate test score |",
        "| ---: | --- | --- | ---: | ---: |",
    ]
    for row in changed:
        lines.append(
            f"| {row['total_score_delta']:+.12f} | {row['section']} | `{row['test_id']}` | "
            f"{row['baseline_test_score']:.12f} | {row['candidate_test_score']:.12f} |"
        )
    lines.extend([
        "",
        "The large drop is therefore not a chemistry-score collapse. It is dominated by: (1) removal of template genes followed by creation of 202 HX genes without SBO or external annotation metadata; and (2) an intentionally empty default medium, which makes the objective infeasible. The official total does **not** score GPR coverage directly, although the unscored GPR tests correctly show that conservative template-GPR removal lowers provisional coverage.",
        "",
        "## GPR completeness gap — do not call this complete Stage1",
        "",
        "The current artifact is a **high-confidence scaffold-mapped core**, not the complete Stage1 model. Its 202 accepted genes and 471 accepted GPR reactions must be read against three different evidence spaces:",
        "",
        "| comparison space | accepted core | comparison | fraction | interpretation |",
        "| --- | ---: | ---: | ---: | --- |",
        f"| iVS declared genes | {gpr_gap['accepted_core']['genes']} | {gpr_gap['ivs1191_reference']['declared_genes']} | {gpr_gap['ivs1191_reference']['candidate_gene_fraction_of_ivs_declared']:.2%} | unsupported T66 genes were intentionally removed |",
        f"| iVS reactions with GPR | {gpr_gap['accepted_core']['gpr_reactions']} | {gpr_gap['ivs1191_reference']['gpr_reactions']} | {gpr_gap['ivs1191_reference']['candidate_gpr_reaction_fraction_of_ivs_gpr_reactions']:.2%} | accepted HX GPRs only |",
        f"| candidate-model non-boundary reactions | {gpr_gap['accepted_core']['gpr_reactions']} | {gpr_gap['accepted_core']['gpr_reactions'] + gpr_gap['accepted_core']['nonboundary_reactions_without_gpr']} | {gpr_gap['accepted_core']['nonboundary_reactions_with_gpr_fraction']:.2%} | 1,392 still lack GPR |",
        f"| three-model unique HX candidate genes | {gpr_gap['accepted_core']['genes']} | {gpr_gap['three_model_candidate_space']['unique_hx_candidate_genes']} | {gpr_gap['three_model_candidate_space']['candidate_gene_fraction_accepted']:.2%} | candidates still require reaction/Boolean/compartment adjudication |",
        f"| HX proteins | {gpr_gap['accepted_core']['genes']} | {gpr_gap['hx_full_evidence_space']['proteins']} | {gpr_gap['hx_full_evidence_space']['accepted_gene_fraction_of_full_proteome']:.2%} | search-space scale, not a target |",
        f"| HX genes in KO union | {gpr_gap['accepted_core']['genes']} | {gpr_gap['hx_full_evidence_space']['genes_with_ko_union_consensus_plus_eggnog_new']} | {gpr_gap['hx_full_evidence_space']['accepted_gene_fraction_relative_to_ko_annotated_space']:.2%} | many KOs are non-model, ambiguous, or not yet reaction-adjudicated |",
        "",
        f"Transport coverage is particularly incomplete: only {gpr_gap['accepted_core']['transport_reactions_with_gpr']}/{gpr_gap['accepted_core']['transport_reactions_total']} transport reactions have GPRs; {gpr_gap['accepted_core']['transport_reactions_without_gpr']} remain without one. The three-model ledger contains {gpr_gap['three_model_candidate_space']['candidate_ledger_rows']:,} candidate rows, {gpr_gap['three_model_candidate_space']['unique_hx_candidate_genes']:,} unique HX candidate genes, and candidates for {gpr_gap['three_model_candidate_space']['template_reaction_instances_with_any_hx_candidate']:,} template-reaction instances. These are leads, not accepted rules.",
        "",
        "A higher MEMOTE score after adding SBO metadata or a bounded default medium would be legitimate QA improvement, but it would not close this completeness gap. The GPR coverage and unresolved ledgers remain independent release gates.",
        "",
        "## MEMOTE 0.17.0 interpretation hazards",
        "",
        "- The installed SBO tests assert `missing_count == total_count`; therefore zero missing SBO terms is reported as a pytest failure, while the metric used for scoring still rewards coverage.",
        "- `test_fast_growth_default` describes growth below 2.81 h-1 as expected, but asserts the opposite boolean.",
        "- `test_find_medium_metabolites` raises `TypeError` because it divides by a list returned by the external-metabolite helper.",
        "- With an infeasible objective, `test_direct_metabolites_in_biomass` attempts `pytest.skip` with a dict and is reported as `TypeError` rather than skipped.",
        "- Several annotation-conformity rows fail because a namespace is absent, not because a present identifier is malformed. Bacterial/human-specific or obsolete gene namespaces and optional reaction/metabolite namespaces must not be fabricated.",
        "",
        "These are classifications, not waivers. The raw HTML/JSON and every failed row remain part of the gate evidence.",
        "",
        "## Priority order",
        "",
        "1. **P0 — safe metadata and condition fixes:** add `SBO:0000243` plus evidence-backed annotations to all accepted HX genes; select one bounded measured-growth medium as the SBML default; rerun MEMOTE and the independent medium/task suite.",
        "2. **P0/P1 — GPR completion without template leakage:** continue evidence-backed non-lipid, lipid, and transporter GPR curation. Never restore T66 rules merely to improve coverage.",
        "3. **P1 — chemistry and feasibility:** repair six mass-balance findings, one charge-balance finding, reaction/SBO metadata, blocked biomass precursors, unbounded flux/cycles, and transporter energetics.",
        "4. **P1 — HX biomass:** replace the provisional iVS hierarchical biomass with measured HX macromolecular/lipid composition and experimentally constrained GAM/NGAM. Do not add GAM to every helper reaction.",
        "5. **P2/P3 — cross-references and tool limitations:** add exact Rhea/SEED/KEGG/chemical mappings, keep custom IDs stable, and run an independently corrected MEMOTE comparison; never manufacture optional namespace accessions.",
        "",
        "## Unique-test catalogue",
        "",
        "| priority | test | failed rows | inherited/new | category | safe fix | HX experiment | chemistry | tool/namespace |",
        "| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |",
    ])
    for test_id, test in sorted(summary["tests"].items(), key=lambda item: (item[1]["priority"], item[0])):
        lines.append(
            f"| {test['priority']} | `{test_id}` | {test['failed_rows']} | "
            f"{test['inherited_rows']}/{test['candidate_new_rows']} | {test['category']} | "
            f"{','.join(test['stage1_safe_fix'])} | {','.join(test['needs_hx_experiment'])} | "
            f"{','.join(test['needs_chemistry_curation'])} | {','.join(test['tool_namespace_not_applicable'])} |"
        )
    lines.extend([
        "",
        "Machine-readable row-level classifications are in `memote_failure_triage.tsv`; full summaries and exact score attribution are in `memote_failure_triage.json`.",
        "",
    ])
    return "\n".join(lines)
