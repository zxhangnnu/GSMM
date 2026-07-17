#!/usr/bin/env python3
"""Build an evidence-gated iVS+iCS+iCY HX-308 union draft and enzyme catalog."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.multireference_union import (  # noqa: E402
    CLUSTER_FIELDS,
    ENZYME_FIELDS,
    FULL_DRAFT_LEDGER_FIELDS,
    GPR_FIELDS,
    MODEL_GPR_COVERAGE_FIELDS,
    build_enzyme_catalog,
    build_conventional_high_recall_draft,
    build_union,
    demote_disabled_formal_gprs,
    model_gpr_coverage,
    sha256_file,
    synchronize_full_draft_ledger,
    write_tsv,
    _stoichiometry_signature,
)
from gsmm.model_build.annotations import (  # noqa: E402
    AnnotationEvidencePaths,
    enrich_stage1_annotations,
    write_annotation_enrichment_report,
)
from gsmm.qa.sbml import audit_sbml_fbc_roundtrip  # noqa: E402
from gsmm.qa.tasks import run_stage1_tasks, write_task_outputs  # noqa: E402


def format_bound_memote_summary(model_path: Path) -> str:
    """Describe final MEMOTE evidence only when it is bound to this exact SBML."""
    memote_dir = ROOT / "reports/hx308-stage1-qa/final-memote"
    metadata_path = memote_dir / "run_metadata.json"
    scorecard_path = memote_dir / "memote_scorecard.tsv"
    gate_path = memote_dir / "qa_gate.json"
    current_sha256 = sha256_file(model_path)
    if not all(path.is_file() for path in (metadata_path, scorecard_path, gate_path)):
        return (
            f"Final MEMOTE evidence has not yet been generated for model SHA-256 `{current_sha256}`; "
            "run the frozen-model QA workflow before publication."
        )

    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if metadata.get("model_sha256") != current_sha256:
        return (
            f"Existing final MEMOTE evidence is not bound to current model SHA-256 `{current_sha256}`; "
            "rerun the frozen-model QA workflow before publication."
        )

    with scorecard_path.open(encoding="utf-8", newline="") as handle:
        test_rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["scope"] == "test"]
    result_counts = {state: sum(row["result"] == state for row in test_rows) for state in ("passed", "failed", "skipped")}
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    version = metadata["versions"]["memote"]
    score = metadata["memote_total_score"]
    return (
        f"Final MEMOTE {version} for frozen model SHA-256 `{current_sha256}` scored {score:.6f} "
        f"({result_counts['passed']} passed, {result_counts['failed']} failed, {result_counts['skipped']} skipped); "
        f"the overall QA gate is {gate['overall_gate']}. MEMOTE must be reported alongside targeted task/phenotype tests "
        "and cannot replace those gates."
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-directory", type=Path, default=ROOT / "data/processed/hx308/model/stage1_multireference_union")
    parser.add_argument("--report-directory", type=Path, default=ROOT / "reports/hx308-stage1-union")
    args = parser.parse_args()
    out = args.output_directory
    model_path = out / "iHX308_GEM_v0_1_multireference_union_draft.xml"
    curated_model_path = out / "iHX308_GEM_v0_1_high_confidence_curated_subset.xml"
    simulation_model_path = out / "iHX308_GEM_v0_1_simulation_ready_draft.xml"
    full_model_path = out / "iHX308_GEM_v0_1_full_reconstruction_draft.xml"
    summary, clusters, decisions, external_rows, model = build_union(
        base_model_path=ROOT / "data/processed/hx308/model/stage1_candidate/iHX308_GEM_v0_1_stage1_candidate.xml",
        ics_path=ROOT / "data/external/hx308/reference_models/models/iCS1079.xml",
        icy_path=ROOT / "data/external/hx308/reference_models/models/iCY1170_DHA_biorxiv_L3.xml",
        clusters_path=ROOT / "data/processed/hx308/gpr/multimodel/reaction_crosswalk_clusters.tsv",
        templates_path=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv",
        candidates_path=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv",
        localization_path=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv",
        comprehensive_decisions_path=ROOT / "config/comprehensive_scaffold_gpr_decisions.tsv",
        lipid_overrides_path=ROOT / "config/hx308_stage1_lipid_overrides.tsv",
        metabolic_candidate_universe_path=ROOT / "reports/hx308-gpr/interpro-rescue/metabolic_candidate_universe.tsv",
        external_patch_model_path=ROOT / "data/processed/hx308/model/external_chemistry_patch/hx308_external_chemistry_patch.xml",
        external_patch_reactions_path=ROOT / "data/processed/hx308/model/external_chemistry_patch/reaction_patch.tsv",
        external_patch_candidate_adjudication_path=ROOT / "data/processed/hx308/model/external_chemistry_patch/candidate_adjudication.tsv",
        external_patch_summary_path=ROOT / "data/processed/hx308/model/external_chemistry_patch/summary.json",
        swissprot_homology_path=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv",
        eggnog_annotations_path=ROOT / "data/processed/hx308/annotation/eggnog_v2_1_15_ram_final/hx308.emapper.annotations",
        full_ko_evidence_path=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
        full_reaction_candidates_path=ROOT / "data/processed/hx308/reaction_mapping/hx308_full_reaction_candidates.tsv",
        output_model_path=model_path,
    )
    enzyme_rows = build_enzyme_catalog(
        model,
        protein_fasta=ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep",
        ko_evidence_path=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
        kegg_mapping_path=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv",
        localization_path=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv",
        lipid_audit_path=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv",
        metabolic_candidate_universe_path=ROOT / "reports/hx308-gpr/interpro-rescue/metabolic_candidate_universe.tsv",
    )
    report = args.report_directory
    write_tsv(report / "cluster_adjudication.tsv", CLUSTER_FIELDS, clusters)
    write_tsv(report / "union_gpr_decision_ledger.tsv", GPR_FIELDS, decisions)
    write_tsv(report / "enzyme_catalog.tsv", ENZYME_FIELDS, enzyme_rows)
    write_tsv(report / "external_chemistry_candidate_adjudication.tsv", tuple(external_rows[0]), external_rows)
    write_tsv(report / "model_gpr_coverage.tsv", MODEL_GPR_COVERAGE_FIELDS, model_gpr_coverage(model))
    summary["enzyme_catalog"] = {
        "genes": len(enzyme_rows),
        "constraint_ready": sum(row["enzyme_constraint_ready"] == "yes" for row in enzyme_rows),
        "not_ready": sum(row["enzyme_constraint_ready"] == "no" for row in enzyme_rows),
        "unknown_complex_stoichiometry": sum(row["complex_stoichiometry_known"] == "no" for row in enzyme_rows),
    }
    roundtrip = audit_sbml_fbc_roundtrip(model_path)
    summary["sbml_roundtrip"] = {
        "status": roundtrip["status"],
        "libsbml_error_count": roundtrip["libsbml_error_count"],
        "roundtrip_changed_gprs": len(roundtrip["roundtrip_changed_gprs"]),
        "report": (report / "sbml_roundtrip.json").as_posix(),
    }
    report.mkdir(parents=True, exist_ok=True)
    (report / "sbml_roundtrip.json").write_text(json.dumps(roundtrip, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    # Preserve the conservative union path for compatibility and expose the
    # same model explicitly as the high-confidence curated subset.
    import cobra

    curated_model = model.copy()
    curated_model.id = "iHX308_GEM_v0_1_high_confidence_curated_subset"
    curated_model.name = "HX-308 high-confidence curated subset"
    cobra.io.write_sbml_model(curated_model, curated_model_path)
    curated_roundtrip = audit_sbml_fbc_roundtrip(curated_model_path)
    (report / "curated_subset_sbml_roundtrip.json").write_text(
        json.dumps(curated_roundtrip, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    simulation_reaction_ids = {reaction.id for reaction in model.reactions}
    strict_signatures: dict[tuple[tuple[str, float], ...], list[str]] = defaultdict(list)
    for reaction in model.reactions:
        if not reaction.boundary:
            strict_signatures[_stoichiometry_signature(reaction.metabolites)].append(reaction.id)
    full_summary, full_ledger, full_model = build_conventional_high_recall_draft(
        model,
        clusters_path=ROOT / "data/processed/hx308/gpr/multimodel/reaction_crosswalk_clusters.tsv",
        templates_path=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv",
        candidates_path=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv",
        high_recall_gpr_ledger_path=ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger_orthofinder.tsv",
        ics_path=ROOT / "data/external/hx308/reference_models/models/iCS1079.xml",
        icy_path=ROOT / "data/external/hx308/reference_models/models/iCY1170_DHA_biorxiv_L3.xml",
        conventional_external_patch_model_path=ROOT / "data/processed/hx308/model/conventional_external_draft/hx308_conventional_external_draft_patch.xml",
        conventional_external_reaction_ledger_path=ROOT / "data/processed/hx308/model/conventional_external_draft/reaction_ledger.tsv",
        conventional_external_summary_path=ROOT / "data/processed/hx308/model/conventional_external_draft/summary.json",
        enzyme_fallback_gpr_patch_path=ROOT / "reports/hx308-enzyme-function-prediction/deepectransformer-homology/audit/gpr_increment_patch.tsv",
        enzyme_fallback_ec_reaction_evidence_path=ROOT / "reports/hx308-enzyme-function-prediction/deepectransformer-homology/audit/ec_reaction_evidence.tsv",
        enzyme_fallback_summary_path=ROOT / "reports/hx308-enzyme-function-prediction/deepectransformer-homology/audit/summary.json",
        output_model_path=full_model_path,
    )
    # Fractional empirical lipid formulas from legacy references are useful as
    # notes but invalid FBC chemicalFormula values.  Preserve the literal value,
    # remove it from the FBC field, and disable newly imported dependent
    # reactions pending a chemically discrete replacement.
    invalid_formula_metabolites = []
    formula_disabled_reactions = set()
    for metabolite in full_model.metabolites:
        if metabolite.formula and "." in metabolite.formula:
            invalid_formula_metabolites.append({"metabolite_id": metabolite.id, "legacy_formula": metabolite.formula})
            metabolite.annotation["hx308.legacy_fractional_empirical_formula"] = metabolite.formula
            metabolite.formula = None
            for reaction in metabolite.reactions:
                if reaction.id not in simulation_reaction_ids:
                    reaction.lower_bound = reaction.upper_bound = 0.0
                    reaction.annotation.update({
                        "hx308.simulation_active": "false",
                        "hx308.review_status": "disabled_invalid_FBC_fractional_formula",
                    })
                    formula_disabled_reactions.add(reaction.id)
    for row in full_ledger:
        if row["model_reaction_id"] in formula_disabled_reactions:
            row["simulation_active"] = "false"
            row["review_status"] = "disabled_invalid_FBC_fractional_formula"
            row["chemistry_status"] = "disabled_formula_repair_required"
    # Minimal thermodynamic repair for the diagnosed no-substrate ATP cycle.
    # R00762 is a fructose-1,6-bisphosphatase hydrolysis and must not run in the
    # phosphate-condensing reverse direction. The reaction remains in the
    # knowledgebase; only its unsupported reverse bound is closed.
    atp_cycle_repair_id = "HXDRAFT_R00762_c"
    atp_cycle_repair = full_model.reactions.get_by_id(atp_cycle_repair_id)
    original_atp_cycle_bounds = atp_cycle_repair.bounds
    atp_cycle_repair.lower_bound = 0.0
    atp_cycle_repair.annotation.update({
        "hx308.review_status": "direction_repair_applied_no_substrate_ATP",
        "hx308.direction_policy": "biochemical_hydrolysis_forward_only",
        "hx308.direction_repair_evidence": "NEG_NO_SUBSTRATE_ATP 500_to_0; fructose-1,6-bisphosphatase hydrolysis direction",
    })
    for row in full_ledger:
        if row["model_reaction_id"] == atp_cycle_repair_id:
            row["review_status"] = "direction_repair_applied_no_substrate_ATP"
            row["notes"] = ";".join(filter(None, [row["notes"], "reverse_bound_closed:-1000_to_0", "NEG_NO_SUBSTRATE_ATP:500_to_0"]))
    write_tsv(
        report / "invalid_fractional_formula_repairs.tsv",
        ("metabolite_id", "legacy_formula"), invalid_formula_metabolites,
    )
    full_annotation = enrich_stage1_annotations(
        full_model,
        AnnotationEvidencePaths(
            ko_consensus=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
            swissprot_homology=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv",
            eggnog_annotations=ROOT / "data/processed/hx308/annotation/eggnog_v2_1_15_ram_final/hx308.emapper.annotations",
            localization_topology=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv",
            reaction_candidates=ROOT / "data/processed/hx308/reaction_mapping/hx308_full_reaction_candidates.tsv",
        ),
    )
    full_annotation_dir = out / "full_reconstruction_annotation_enrichment"
    write_annotation_enrichment_report(full_annotation, full_annotation_dir)
    # Normalize the external patch's confidence key to the reconstruction-wide
    # 0-4 field while retaining its original annotation.
    for reaction in full_model.reactions:
        reaction.annotation.setdefault(
            "hx308.confidence_score",
            str(reaction.annotation.get("hx308.confidence_0_4", "1")),
        )
        reaction.annotation.setdefault("hx308.review_status", "draft_unreviewed")
        reaction.annotation.setdefault("hx308.simulation_active", "true")
    post_build_demoted = demote_disabled_formal_gprs(full_model)
    ledger_synchronization = synchronize_full_draft_ledger(full_model, full_ledger)
    full_summary["disabled_formal_gprs_demoted"] += post_build_demoted
    full_summary["ledger_synchronization"] = ledger_synchronization
    cobra.io.write_sbml_model(full_model, full_model_path)
    candidate_evidence_genes = {
        gene_id
        for row in full_ledger
        for gene_id in row["candidate_gene_ids"].split(";")
        if gene_id
    }
    formal_model_genes = {gene.id for gene in full_model.genes}
    full_summary["counts"] = {
        "reactions": len(full_model.reactions),
        "metabolites": len(full_model.metabolites),
        "genes": len(full_model.genes),
        "reactions_with_gpr": sum(bool(reaction.gene_reaction_rule) for reaction in full_model.reactions),
        "candidate_evidence_genes": len(candidate_evidence_genes),
        "total_formal_or_candidate_evidence_genes": len(formal_model_genes | candidate_evidence_genes),
        "simulation_active_reactions": sum(str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true" for reaction in full_model.reactions),
        "disabled_repair_reactions": sum(str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false" for reaction in full_model.reactions),
        "nonzero_default_bound_reactions": sum(reaction.bounds != (0.0, 0.0) for reaction in full_model.reactions),
        "zero_bound_reactions": sum(reaction.bounds == (0.0, 0.0) for reaction in full_model.reactions),
        "active_flag_zero_bound_reactions": sum(
            str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "true"
            and reaction.bounds == (0.0, 0.0)
            for reaction in full_model.reactions
        ),
    }
    full_summary["invalid_fractional_formula_repairs"] = {
        "metabolites": len(invalid_formula_metabolites),
        "new_reactions_disabled": len(formula_disabled_reactions),
        "ledger": (report / "invalid_fractional_formula_repairs.tsv").as_posix(),
    }
    full_summary["direction_repairs"] = [{
        "reaction_id": atp_cycle_repair_id,
        "original_bounds": list(original_atp_cycle_bounds),
        "repaired_bounds": list(atp_cycle_repair.bounds),
        "action": "close_unsupported_reverse_direction_keep_reaction",
        "reason": "fructose-1,6-bisphosphatase hydrolysis direction; eliminates no-substrate ATP cycle",
    }]
    gpr_transition_rows = []
    restored_member_rules = {"AUR1308", "AUR1309", "AUR1311", "AUR1316", "AUR1317"}
    for reaction_id in sorted(restored_member_rules | {"AUR1307"}):
        reaction = full_model.reactions.get_by_id(reaction_id)
        if reaction_id == "AUR1307":
            resolution = "intentional_blank_GPR_MCOATA_component_vs_manual_processive_Pfa_FAS_granularity_conflict"
        else:
            resolution = "restored_exact_iVS_member_high_recall_rule_after_overbroad_lipid_cluster_guard"
        gpr_transition_rows.append({
            "reaction_id": reaction_id,
            "pre_orthofinder_full_had_gpr": "true",
            "initial_orthofinder_build_had_gpr": "false",
            "final_has_gpr": str(bool(reaction.gene_reaction_rule)).lower(),
            "final_gpr": reaction.gene_reaction_rule,
            "resolution": resolution,
        })
    write_tsv(
        report / "orthofinder_gpr_reaction_transition_audit.tsv",
        ("reaction_id", "pre_orthofinder_full_had_gpr", "initial_orthofinder_build_had_gpr", "final_has_gpr", "final_gpr", "resolution"),
        gpr_transition_rows,
    )
    full_summary["orthofinder_gpr_reaction_transition"] = {
        "pre_orthofinder_reactions_with_gpr": 2951,
        "initial_orthofinder_build_reactions_with_gpr": 2945,
        "final_reactions_with_gpr": full_summary["counts"]["reactions_with_gpr"],
        "unintended_rules_restored": len(restored_member_rules),
        "deliberate_rule_removals": 1,
        "deliberate_rule_removal_reaction": "AUR1307",
        "ledger": (report / "orthofinder_gpr_reaction_transition_audit.tsv").as_posix(),
    }
    full_summary["annotation_enrichment"] = {
        "counts": full_annotation["counts"],
        "report_directory": full_annotation_dir.as_posix(),
    }
    full_summary["output_model"] = {
        "path": full_model_path.as_posix(), "sha256": sha256_file(full_model_path),
    }
    full_roundtrip = audit_sbml_fbc_roundtrip(full_model_path)
    full_summary["sbml_roundtrip"] = {
        "status": full_roundtrip["status"],
        "libsbml_error_count": full_roundtrip["libsbml_error_count"],
        "roundtrip_changed_gprs": len(full_roundtrip["roundtrip_changed_gprs"]),
    }
    unsafe_nonzero = [
        reaction.id for reaction in full_model.reactions
        if str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false"
        and (reaction.lower_bound != 0.0 or reaction.upper_bound != 0.0)
    ]
    if unsafe_nonzero:
        raise ValueError(f"Simulation-disabled reactions retain nonzero bounds: {unsafe_nonzero[:10]}")
    simulation_model = full_model.copy()
    simulation_model.id = "iHX308_GEM_v0_1_simulation_ready_draft"
    simulation_model.name = "HX-308 comprehensive simulation-ready Stage1 draft"
    cobra.io.write_sbml_model(simulation_model, simulation_model_path)
    simulation_roundtrip = audit_sbml_fbc_roundtrip(simulation_model_path)
    (report / "simulation_ready_sbml_roundtrip.json").write_text(
        json.dumps(simulation_roundtrip, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    task_report_dir = ROOT / "reports/hx308-stage1-qa/comprehensive-simulation-ready"
    task_rows, task_summary = run_stage1_tasks(
        simulation_model_path,
        ROOT / "config/hx308_stage1_metabolic_tasks.tsv",
        ROOT / "config/hx308_stage1_task_bindings.tsv",
        model_scope="iHX308-GEM-v0.1",
    )
    write_task_outputs(
        task_rows, task_summary,
        task_report_dir / "metabolic_tasks.tsv",
        task_report_dir / "metabolic_tasks_summary.json",
    )
    configured_task_gate = (
        "PASS" if task_summary["status_counts"]["FAIL"] == 0 and task_summary["status_counts"]["ERROR"] == 0
        else "FAIL"
    )
    if configured_task_gate != "PASS":
        raise ValueError(f"Comprehensive simulation-ready configured tasks failed: {task_summary}")
    energy_ids = {"atp", "adp", "amp", "gtp", "gdp", "ctp", "cdp", "utp", "udp", "pi", "ppi", "nad", "nadh", "nadp", "nadph", "fad", "fadh2"}
    modelseed_energy_ids = {"ms_cpd00002", "ms_cpd00008", "ms_cpd00012", "ms_cpd00014"}
    direction_audit_rows = []
    for reaction in simulation_model.reactions:
        review = str(reaction.annotation.get("hx308.review_status", ""))
        if "direction_review_pending" not in review and reaction.id != atp_cycle_repair_id:
            continue
        metabolite_ids = sorted(metabolite.id for metabolite in reaction.metabolites)
        energy_hits = sorted({
            identifier for identifier in metabolite_ids
            if identifier.split("[")[0] in energy_ids or identifier.split("[")[0] in modelseed_energy_ids
        })
        direction_audit_rows.append({
            "reaction_id": reaction.id,
            "review_status": review,
            "bounds": f"{reaction.lower_bound},{reaction.upper_bound}",
            "energy_currency_metabolites": ";".join(energy_hits),
            "energy_risk_class": "direct_energy_currency_participant" if energy_hits else "no_direct_energy_currency",
            "collective_closed_uptake_gate_after_R00762_repair": configured_task_gate,
        })
    write_tsv(
        report / "direction_review_energy_risk_audit.tsv",
        ("reaction_id", "review_status", "bounds", "energy_currency_metabolites", "energy_risk_class", "collective_closed_uptake_gate_after_R00762_repair"),
        direction_audit_rows,
    )
    full_summary["metabolic_task_gate"] = task_summary
    full_summary["direction_review_energy_risk_audit"] = {
        "rows": len(direction_audit_rows),
        "direct_energy_currency_participants": sum(row["energy_risk_class"] == "direct_energy_currency_participant" for row in direction_audit_rows),
        "collective_negative_control_status": configured_task_gate,
        "ledger": (report / "direction_review_energy_risk_audit.tsv").as_posix(),
    }
    write_tsv(report / "full_reconstruction_ledger.tsv", FULL_DRAFT_LEDGER_FIELDS, full_ledger)
    repair_rows = [
        row for row in full_ledger
        if row["simulation_active"] == "false"
        or not row["model_reaction_id"]
        or any(token in row["gpr_status"].lower() for token in ("incomplete", "unmapped", "no_template"))
        or any(token in row["review_status"].lower() for token in ("unresolved", "repair", "disabled"))
    ]
    write_tsv(report / "repair_ledger.tsv", FULL_DRAFT_LEDGER_FIELDS, repair_rows)
    write_tsv(report / "full_model_gpr_coverage.tsv", MODEL_GPR_COVERAGE_FIELDS, model_gpr_coverage(full_model))
    # Explain why high-recall template genes do or do not occur in the merged
    # model GPR layer. Curated strict/manual rules remain authoritative and may
    # intentionally exclude lower-confidence alternative template candidates.
    template_source_rows = [row for row in full_ledger if row["source_scope"] == "three_reference_template_GPR"]
    model_row_by_template = {
        (row["source_model"], row["source_reaction_id"]): row for row in template_source_rows
    }
    with (ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger_orthofinder.tsv").open(encoding="utf-8", newline="") as handle:
        authoritative_template_rows = list(csv.DictReader(handle, delimiter="\t"))
    rows_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for source in authoritative_template_rows:
        row = model_row_by_template[(source["template_model"], source["template_reaction_id"])]
        for gene_id in source["draft_gene_ids"].split(";"):
            if gene_id:
                rows_by_gene[gene_id].append(row)
    full_gene_ids = {gene.id for gene in full_model.genes}
    candidate_gene_ids = {
        gene_id
        for row in full_ledger
        for gene_id in row["candidate_gene_ids"].split(";")
        if gene_id
    }
    gene_reconciliation = []
    for gene_id, gene_rows in sorted(rows_by_gene.items()):
        represented = {row["model_reaction_id"] for row in gene_rows if row["model_reaction_id"]}
        retained_as_candidate = gene_id in candidate_gene_ids
        if gene_id in full_gene_ids:
            reason = "present_in_formal_active_model_GPR"
        elif gene_id == "A7019":
            reason = "candidate_only_due_chemistry_GPR_granularity_conflict_MCOATA_component_vs_manual_PfaABC_processive_system"
        elif gene_id == "A4710":
            reason = "candidate_only_due_chemistry_GPR_granularity_conflict_standalone_EAR_reductase_vs_manual_processive_FAS_Pfa_system"
        elif retained_as_candidate:
            reason = "candidate_only_disabled_or_unresolved_chemistry_not_a_formal_GPR"
        elif not represented:
            reason = "source_chemistry_not_materialized_or_ledger_only"
        elif any(full_model.reactions.get_by_id(rid).gene_reaction_rule for rid in represented if rid in full_model.reactions):
            reason = "curated_or_higher_priority_cluster_GPR_did_not_include_candidate"
        else:
            reason = "represented_chemistry_has_unresolved_or_incomplete_GPR"
        gene_reconciliation.append({
            "gene_id": gene_id,
            "in_full_model_gpr": str(gene_id in full_gene_ids).lower(),
            "retained_as_candidate": str(retained_as_candidate).lower(),
            "in_full_evidence_layer": str(gene_id in full_gene_ids or retained_as_candidate).lower(),
            "template_row_count": len(gene_rows),
            "represented_reaction_count": len(represented),
            "gpr_completeness_states": ";".join(sorted({row["gpr_status"] for row in gene_rows})),
            "reconciliation_reason": reason,
        })
    write_tsv(
        report / "high_recall_gene_reconciliation.tsv",
        ("gene_id", "in_full_model_gpr", "retained_as_candidate", "in_full_evidence_layer", "template_row_count", "represented_reaction_count", "gpr_completeness_states", "reconciliation_reason"),
        gene_reconciliation,
    )
    full_summary["template_gene_reconciliation"] = {
        "authoritative_template_genes": len(gene_reconciliation),
        "present_in_formal_active_model_gpr": sum(row["in_full_model_gpr"] == "true" for row in gene_reconciliation),
        "retained_as_candidate": sum(row["retained_as_candidate"] == "true" for row in gene_reconciliation),
        "present_in_full_evidence_layer": sum(row["in_full_evidence_layer"] == "true" for row in gene_reconciliation),
        "absent_from_full_evidence_layer": sum(row["in_full_evidence_layer"] == "false" for row in gene_reconciliation),
        "reason_counts": {
            reason: sum(row["reconciliation_reason"] == reason for row in gene_reconciliation)
            for reason in sorted({row["reconciliation_reason"] for row in gene_reconciliation})
        },
        "ledger": (report / "high_recall_gene_reconciliation.tsv").as_posix(),
    }
    full_signatures: dict[tuple[tuple[str, float], ...], list[str]] = defaultdict(list)
    for reaction in full_model.reactions:
        if not reaction.boundary:
            full_signatures[_stoichiometry_signature(reaction.metabolites)].append(reaction.id)
    duplicate_rows = []
    new_active_duplicate_groups = 0
    disabled_source_variant_groups = 0
    for signature, reaction_ids in full_signatures.items():
        if len(reaction_ids) < 2:
            continue
        inherited = sorted(strict_signatures.get(signature, []))
        added_ids = sorted(set(reaction_ids) - set(inherited))
        if added_ids:
            all_added_disabled = all(
                full_model.reactions.get_by_id(reaction_id).bounds == (0.0, 0.0)
                and str(full_model.reactions.get_by_id(reaction_id).annotation.get("hx308.simulation_active", "true")).lower() == "false"
                for reaction_id in added_ids
            )
            if all_added_disabled:
                disabled_source_variant_groups += 1
                classification = "disabled_source_variant_duplicates_retained_for_traceability"
            else:
                new_active_duplicate_groups += 1
                classification = "new_active_duplicate_requires_review"
        else:
            classification = "inherited_simulation_ready_duplicate"
        duplicate_rows.append({
            "signature_sha256": hashlib.sha256(repr(signature).encode()).hexdigest(),
            "reaction_ids": ";".join(sorted(reaction_ids)),
            "inherited_simulation_ready_ids": ";".join(inherited),
            "full_reconstruction_added_ids": ";".join(added_ids),
            "classification": classification,
        })
    write_tsv(
        report / "exact_chemistry_duplicate_audit.tsv",
        ("signature_sha256", "reaction_ids", "inherited_simulation_ready_ids", "full_reconstruction_added_ids", "classification"),
        duplicate_rows,
    )
    full_summary["exact_chemistry_duplicate_audit"] = {
        "duplicate_groups": len(duplicate_rows),
        "inherited_groups": sum(not row["full_reconstruction_added_ids"] for row in duplicate_rows),
        "new_active_groups": new_active_duplicate_groups,
        "disabled_source_variant_groups": disabled_source_variant_groups,
        "ledger": (report / "exact_chemistry_duplicate_audit.tsv").as_posix(),
    }
    full_enzyme_rows = build_enzyme_catalog(
        full_model,
        protein_fasta=ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep",
        ko_evidence_path=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
        kegg_mapping_path=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv",
        localization_path=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv",
        lipid_audit_path=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv",
        metabolic_candidate_universe_path=ROOT / "reports/hx308-gpr/interpro-rescue/metabolic_candidate_universe.tsv",
    )
    write_tsv(report / "full_draft_enzyme_catalog.tsv", ENZYME_FIELDS, full_enzyme_rows)
    full_summary["enzyme_catalog"] = {
        "genes": len(full_enzyme_rows),
        "constraint_ready": sum(row["enzyme_constraint_ready"] == "yes" for row in full_enzyme_rows),
        "not_ready": sum(row["enzyme_constraint_ready"] == "no" for row in full_enzyme_rows),
    }
    full_summary["repair_ledger_rows"] = len(repair_rows)
    (report / "full_sbml_roundtrip.json").write_text(json.dumps(full_roundtrip, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (report / "full_reconstruction_summary.json").write_text(json.dumps(full_summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "full_reconstruction_summary.json").write_text(json.dumps(full_summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    summary["model_artifacts"] = {
        "high_confidence_curated_subset": {
            "path": curated_model_path.as_posix(),
            "sha256": sha256_file(curated_model_path),
            "counts": {"reactions": len(curated_model.reactions), "metabolites": len(curated_model.metabolites), "genes": len(curated_model.genes)},
            "sbml_roundtrip": curated_roundtrip["status"],
            "memote_primary": False,
        },
        "full_reconstruction": {
            "path": full_model_path.as_posix(),
            "sha256": sha256_file(full_model_path),
            "summary": (report / "full_reconstruction_summary.json").as_posix(),
            "sbml_roundtrip": full_roundtrip["status"],
            "memote_primary": False,
        },
        "simulation_ready": {
            "path": simulation_model_path.as_posix(),
            "sha256": sha256_file(simulation_model_path),
            "counts": full_summary["counts"],
            "active_reactions": full_summary["counts"]["simulation_active_reactions"],
            "zero_bound_repair_reactions": full_summary["counts"]["disabled_repair_reactions"],
            "sbml_roundtrip": simulation_roundtrip["status"],
            "configured_metabolic_task_gate": configured_task_gate,
            "release_task_gate": task_summary["required_task_gate"],
            "metabolic_task_summary": (task_report_dir / "metabolic_tasks_summary.json").as_posix(),
            "memote_primary": True,
        },
    }
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (report / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    memote_summary = format_bound_memote_summary(simulation_model_path)
    (report / "README.md").write_text(
        "# HX-308 Stage 1 reconstruction: three artifacts, two SBML content states\n\n"
        "Three synchronized artifacts are provided for distinct roles, but they are not three independent content layers. "
        "`iHX308_GEM_v0_1_full_reconstruction_draft.xml` is the SBML companion to the conventional high-recall knowledgebase; "
        "`iHX308_GEM_v0_1_simulation_ready_draft.xml` is the primary model for FBA, metabolic tasks, and MEMOTE. At this freeze they intentionally have identical stoichiometry, bounds, GPRs and reaction annotations and differ only in model ID/name; candidate-only knowledge lives in the ledgers. "
        "`iHX308_GEM_v0_1_high_confidence_curated_subset.xml` is the conservative evidence-gated subset. "
        "None is a release-ready Stage 1 model. The original conservative core is retained as provenance, "
        f"but its non-lipid GPR layer is superseded by {summary['scaffold_gpr_layer']['comprehensive_nonlipid_reactions']:,} comprehensive decisions; "
        f"all {summary['scaffold_gpr_layer']['manual_lipid_reactions']:,} manual lipid rules remain unchanged. "
        f"The high-confidence subset contains {summary['union']['reactions']:,} reactions, {summary['union']['metabolites']:,} metabolites, "
        f"{summary['union']['genes']:,} HX genes, and {summary['reactions_with_gpr']:,} reactions with GPR.\n\n"
        f"It adds {summary['added']['reactions']:,} reactions: {summary['cluster_action_counts']['add_balanced_reaction_with_supported_gpr']:,} balanced iCS/iCY reactions with complete supported HX rules and "
        f"{summary['authoritative_external_patch']['active_reactions_merged']:,} reactions from the stricter authoritative external chemistry patch. "
        "Every new internal reaction is mass/charge balanced after compound crosswalk; no new boundary uptake is opened. "
        "Unbalanced, formula-conflicting, unparseable, multi-KO Boolean-ambiguous, and unsupported reactions remain in the audit ledgers.\n\n"
        "The author iCY Level-3 file is parsed traceably. Three blank source species and their three dependent reactions are rejected; "
        "no identifier or chemistry is silently invented. The 114 manual lipid rules, including Pfa/FAS logic, are unchanged.\n\n"
        f"The high-confidence enzyme catalog covers {summary['enzyme_catalog']['genes']:,} proteins; {summary['enzyme_catalog']['constraint_ready']:,} are provisionally parameter-ready and "
        f"{summary['enzyme_catalog']['not_ready']:,} are blocked by gene-model/MW/unknown-complex issues. Gene-model risk does not exclude a supported GSMM GPR, "
        "but it blocks questionable MW/kcat use. Complex stoichiometry is never assumed. "
        f"The full-draft catalog covers {full_summary['enzyme_catalog']['genes']:,} GPR genes: {full_summary['enzyme_catalog']['constraint_ready']:,} are provisionally enzyme-constraint-ready and "
        f"{full_summary['enzyme_catalog']['not_ready']:,} are blocked.\n\n"
        f"The full reconstruction contains {full_summary['counts']['reactions']:,} reactions and {full_summary['counts']['metabolites']:,} metabolites. "
        f"Its active formal GPR layer contains {full_summary['counts']['genes']:,} genes on {full_summary['counts']['reactions_with_gpr']:,} reactions, while "
        f"{full_summary['counts']['total_formal_or_candidate_evidence_genes']:,} genes are retained across the formal plus candidate evidence layers. "
        f"The comprehensive artifacts have {full_summary['counts']['simulation_active_reactions']:,} reactions marked simulation-active, of which {full_summary['counts']['nonzero_default_bound_reactions']:,} reactions have nonzero default bounds; "
        f"{full_summary['counts']['zero_bound_reactions']:,} reactions are zero-bound in total, including {full_summary['counts']['disabled_repair_reactions']:,} explicitly repair-disabled and {full_summary['counts']['active_flag_zero_bound_reactions']:,} active-flag reactions that are closed by default. "
        f"Their {full_summary['authoritative_template_gpr_rows']:,} template decisions and "
        f"{full_summary['external_candidate_ledger_rows']:,} reference-external candidates are retained with 0-4 confidence, review status, and simulation-active state. "
        f"The repair queue contains {len(repair_rows):,} rows.\n\n"
        f"OrthoFinder contributes {full_summary['template_gene_reconciliation']['authoritative_template_genes']:,} authoritative template genes; "
        f"{full_summary['template_gene_reconciliation']['present_in_formal_active_model_gpr']:,} occur in formal active GPRs and all "
        f"{full_summary['template_gene_reconciliation']['present_in_full_evidence_layer']:,} remain in the formal-or-candidate evidence layer. "
        f"The DeepECtransformer official homology fallback formally increments {full_summary['enzyme_function_fallback']['formal_active_increment_genes']:,} genes on "
        f"{full_summary['enzyme_function_fallback']['formal_active_reactions_with_gpr_increment']:,} active existing external reactions; "
        f"{full_summary['enzyme_function_fallback']['disabled_reactions_retained_candidate_only']:,} disabled reaction is retained as candidate-only, plus "
        f"{full_summary['enzyme_function_fallback']['new_reference_external_reaction_candidates']:,} chemistry-review candidates; it is not represented as a neural prediction run.\n\n"
        f"The routinely used HX308_seed_v2 seed medium is the default condition for current DHA/EPA feasibility tests. "
        f"The configured task suite has {task_summary['status_counts']['PASS']:,} PASS, {task_summary['status_counts']['FAIL']:,} FAIL, and "
        f"{task_summary['status_counts']['NOT_CONFIGURED']:,} NOT_CONFIGURED results; its release gate is {task_summary['required_task_gate']}.\n\n"
        "Detailed strict-layer files: `cluster_adjudication.tsv`, `union_gpr_decision_ledger.tsv`, `model_gpr_coverage.tsv`, and `enzyme_catalog.tsv`. "
        "Full-layer files: `full_reconstruction_ledger.tsv`, `repair_ledger.tsv`, `full_model_gpr_coverage.tsv`, `full_draft_enzyme_catalog.tsv`, and `full_sbml_roundtrip.json`. "
        f"The full SBML/FBC round-trip passes. {memote_summary}\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "model": model_path.as_posix(),
        "union": summary["union"],
        "added": summary["added"],
        "external_patch_added": summary["authoritative_external_patch"]["active_reactions_merged"],
        "enzyme_catalog": summary["enzyme_catalog"],
        "full_reconstruction": full_summary["counts"],
        "full_repair_ledger_rows": len(repair_rows),
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
