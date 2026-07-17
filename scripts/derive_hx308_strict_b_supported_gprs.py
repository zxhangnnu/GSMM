#!/usr/bin/env python3
"""Derive strict three-model B-supported GPR decisions for Stage 1.

Only iVS1191 scaffold reaction IDs are eligible.  Every accepted decision must
pass exact/reliable chemistry, two-reference Boolean agreement, unique
high-coverage Aurli1 RBH, independent HX KO support, localization, integrity,
and non-lipid gates.  This is intentionally a high-specificity decision set.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.multimodel import lipid_categories, parse_sbml_templates  # noqa: E402
from gsmm.gpr.strict_acceptance import (  # noqa: E402
    StrictThresholds,
    canonical_gpr_shape,
    canonical_gpr_topology,
    cytosolic_localization_conflict,
    eggnog_requires_downgrade,
    requires_manual_lipid_review,
    strict_rbh_pass,
    substitute_gpr_leaves,
)


DECISION_FIELDS = (
    "decision_id", "reaction_id", "proposed_gpr", "acceptance_state", "evidence_grade",
    "decision_source", "evidence_refs", "curator", "notes",
)
AUDIT_FIELDS = (
    "reaction_id", "reaction_name", "gate_result", "first_failed_gate", "failure_detail",
    "crosswalk_basis", "iCS_reaction_id", "iCY_reaction_id", "iCS_gpr", "iCY_gpr",
    "proposed_hx_gpr", "mapped_hx_genes", "lipid_categories", "manual_lipid_reason",
    "acceptance_state", "evidence_grade", "owner_review_state",
)
LEAF_FIELDS = (
    "decision_id", "reaction_id", "iCS_reaction_id", "iCY_reaction_id", "aurli1_leaf_id",
    "hx_gene_id", "orthology_classification", "reciprocal_best", "pident", "aurli1_coverage",
    "hx_coverage", "near_best_hx_count", "iVS_template_leaf_ids", "hx_ko_ids",
    "hx_ko_evidence_statuses", "eggnog_ko_ids", "eggnog_shared_ko_ids",
    "eggnog_comparison_class", "wolf_primary_compartment", "tmbed_signal_peptide",
    "tmbed_alpha_tm_count", "tmbed_multipass", "integrity_gate",
    "orthology_evidence_ref", "function_evidence_ref", "localization_evidence_ref",
    "eggnog_evidence_ref", "acceptance_state",
)
EGGNOG_CONFLICT_FIELDS = (
    "decision_candidate_id", "reaction_id", "proposed_hx_gpr", "hx_gene_id",
    "consensus_ko_ids", "eggnog_ko_ids", "comparison_class", "independent_resolution",
    "gate_action", "evidence_ref", "acceptance_state",
)
LIPID_FIELDS = (
    "reaction_id", "reaction_name", "lipid_categories", "manual_review_reason",
    "template_gpr", "iCS_reaction_ids", "iCY_reaction_ids", "strict_rbh_hx_candidates",
    "manual_review_requirement", "pfa_pptase_policy", "acceptance_state",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def safe_id(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]", "_", value)


def exact_anchor_count(reactions: tuple[object, object, object]) -> int:
    return sum(
        left.chemistry_signature == right.chemistry_signature
        for index, left in enumerate(reactions)
        for right in reactions[index + 1:]
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model-dir", type=Path, default=ROOT / "data/external/hx308/reference_models/models")
    parser.add_argument("--orthology", type=Path, default=ROOT / "data/processed/hx308/gpr/aurli1_orthology/aurli1_to_hx308_orthology.tsv")
    parser.add_argument("--candidate-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv")
    parser.add_argument("--localization", type=Path, default=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv")
    parser.add_argument("--eggnog-ko-comparison", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv")
    parser.add_argument("--lipid-priority", type=Path, default=ROOT / "config/hx308_lipid_priority_genes.tsv")
    parser.add_argument("--lipid-gene-audit", type=Path, default=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    parser.add_argument("--decisions", type=Path, default=ROOT / "config/hx308_stage1_accepted_gpr_decisions.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/strict-b-supported")
    parser.add_argument("--built-model-dir", type=Path, default=ROOT / "data/processed/hx308/model/stage1_strict_b_supported")
    parser.add_argument("--minimum-identity", type=float, default=40.0)
    parser.add_argument("--minimum-query-coverage", type=float, default=70.0)
    parser.add_argument("--minimum-subject-coverage", type=float, default=70.0)
    args = parser.parse_args()

    thresholds = StrictThresholds(
        minimum_identity=args.minimum_identity,
        minimum_query_coverage=args.minimum_query_coverage,
        minimum_subject_coverage=args.minimum_subject_coverage,
    )
    specifications = (
        ("iVS1191", "iVS1191.xml"),
        ("iCS1079", "iCS1079.xml"),
        ("iCY1170_DHA", "iCY1170_DHA.xml"),
    )
    audits = {
        model_id: parse_sbml_templates(args.model_dir / filename, model_id)
        for model_id, filename in specifications
    }
    reliable_indexes: dict[str, dict[str, list[object]]] = {}
    for model_id, audit in audits.items():
        index: dict[str, list[object]] = defaultdict(list)
        for reaction in audit.reactions:
            if reaction.metabolite_count >= 2 and reaction.identifier_signature:
                index[reaction.identifier_signature].append(reaction)
        reliable_indexes[model_id] = dict(index)

    orthology = {row["aurli1_gene_id"]: row for row in read_tsv(args.orthology)}
    localization = {row["gene_id"]: row for row in read_tsv(args.localization)}
    eggnog_comparison = {row["gene_id"]: row for row in read_tsv(args.eggnog_ko_comparison)}
    priority_rows = read_tsv(args.lipid_priority)
    priority_genes = {row["gene_id"] for row in priority_rows}
    lipid_integrity = {row["gene_id"]: row for row in read_tsv(args.lipid_gene_audit)}

    ivs_function: dict[str, dict[str, list[dict[str, str]]]] = defaultdict(lambda: defaultdict(list))
    for row in read_tsv(args.candidate_ledger):
        if row["template_model"] != "iVS1191" or row["mapping_basis"] != "iVS1191_leaf_shared_KO_candidate":
            continue
        ivs_function[row["template_reaction_id"]][row["hx_gene_id"]].append(row)

    decisions: list[dict[str, object]] = []
    gate_rows: list[dict[str, object]] = []
    leaf_rows: list[dict[str, object]] = []
    lipid_rows: list[dict[str, object]] = []
    eggnog_conflict_rows: list[dict[str, object]] = []
    counts: Counter[str] = Counter()

    for ivs in audits["iVS1191"].reactions:
        row: dict[str, object] = {
            "reaction_id": ivs.reaction_id,
            "reaction_name": ivs.reaction_name,
            "gate_result": "unresolved",
            "first_failed_gate": "",
            "failure_detail": "",
            "crosswalk_basis": "",
            "iCS_reaction_id": "",
            "iCY_reaction_id": "",
            "iCS_gpr": "",
            "iCY_gpr": "",
            "proposed_hx_gpr": "",
            "mapped_hx_genes": "",
            "lipid_categories": ";".join(lipid_categories(ivs)),
            "manual_lipid_reason": "",
            "acceptance_state": "unresolved",
            "evidence_grade": "C_candidate",
            "owner_review_state": "pending_project_owner_and_independent_review",
        }

        def fail(gate: str, detail: str) -> None:
            row["first_failed_gate"] = gate
            row["failure_detail"] = detail
            counts[gate] += 1

        if not ivs.gpr:
            fail("iVS_scaffold_gpr_missing", "No iVS1191 template GPR; single-model or gap evidence cannot be accepted")
            gate_rows.append(row)
            continue

        matches = {
            model_id: reliable_indexes[model_id].get(ivs.identifier_signature, [])
            for model_id in ("iCS1079", "iCY1170_DHA")
        }
        if any(len(values) != 1 for values in matches.values()):
            fail(
                "three_model_crosswalk_not_unique",
                f"iCS_matches={len(matches['iCS1079'])};iCY_matches={len(matches['iCY1170_DHA'])}",
            )
            gate_rows.append(row)
            continue
        ics, icy = matches["iCS1079"][0], matches["iCY1170_DHA"][0]
        row.update({
            "iCS_reaction_id": ics.reaction_id, "iCY_reaction_id": icy.reaction_id,
            "iCS_gpr": ics.gpr, "iCY_gpr": icy.gpr,
        })
        trio = (ivs, ics, icy)
        anchors = exact_anchor_count(trio)
        if anchors < 1:
            fail("crosswalk_lacks_exact_chemistry_anchor", "Only normalized metabolite-ID chemistry agrees")
            gate_rows.append(row)
            continue
        row["crosswalk_basis"] = f"normalized_metabolite_id_chemistry+exact_chemistry_pair_anchors:{anchors}"
        if not (ivs.reversible == ics.reversible == icy.reversible):
            fail("directionality_conflict", f"reversible={ivs.reversible},{ics.reversible},{icy.reversible}")
            gate_rows.append(row)
            continue
        if not (ivs.compartments == ics.compartments == icy.compartments):
            fail("compartment_context_conflict", f"compartments={ivs.compartments},{ics.compartments},{icy.compartments}")
            gate_rows.append(row)
            continue
        if ivs.compartments != ("c",):
            fail("noncytosolic_context_requires_manual_review", f"compartments={ivs.compartments}")
            gate_rows.append(row)
            continue
        if not ics.gpr or not icy.gpr:
            fail("two_reference_gpr_missing", f"iCS_gpr={bool(ics.gpr)};iCY_gpr={bool(icy.gpr)}")
            gate_rows.append(row)
            continue
        if canonical_gpr_topology(ics.gpr) != canonical_gpr_topology(icy.gpr):
            fail("two_reference_boolean_or_leaf_conflict", "Canonical iCS and iCY GPRs differ")
            gate_rows.append(row)
            continue
        if canonical_gpr_shape(ivs.gpr) != canonical_gpr_shape(ics.gpr):
            fail(
                "three_model_boolean_shape_conflict",
                "iVS Boolean structure/leaf count differs from the identical iCS+iCY structure",
            )
            gate_rows.append(row)
            continue

        leaf_mapping: dict[str, str] = {}
        rbh_failures: list[str] = []
        for leaf in ics.genes:
            passed, reason = strict_rbh_pass(orthology.get(leaf, {}), thresholds)
            if not passed:
                rbh_failures.append(f"{leaf}:{reason}")
            else:
                leaf_mapping[leaf] = orthology[leaf]["best_hx_gene_id"]
        if rbh_failures:
            fail("strict_RBH_gate_failed", ";".join(rbh_failures))
            gate_rows.append(row)
            continue
        proposed_gpr = substitute_gpr_leaves(ics.gpr, leaf_mapping)
        mapped_genes = sorted(set(leaf_mapping.values()))
        row["proposed_hx_gpr"] = proposed_gpr
        row["mapped_hx_genes"] = ";".join(mapped_genes)

        manual_lipid, lipid_reason = requires_manual_lipid_review(
            ivs.reaction_id, ivs.reaction_name, lipid_categories(ivs), mapped_genes, priority_genes
        )
        if manual_lipid:
            row["manual_lipid_reason"] = lipid_reason
            fail("lipid_network_requires_manual_review", lipid_reason)
            policy = (
                "PfaA/PfaB/PfaC product GPR must be curated separately from A4585 PPTase activation; "
                "never append PPTase as a fourth AND leaf."
                if "PUFA_synthase" in lipid_categories(ivs) or any(gene in {"A1592", "A1593", "A1117", "A4585"} for gene in mapped_genes)
                else "No bulk template transfer; resolve substrate, compartment, paralog and Boolean logic per reaction."
            )
            lipid_rows.append({
                "reaction_id": ivs.reaction_id,
                "reaction_name": ivs.reaction_name,
                "lipid_categories": ";".join(lipid_categories(ivs)),
                "manual_review_reason": lipid_reason,
                "template_gpr": ivs.gpr,
                "iCS_reaction_ids": ics.reaction_id,
                "iCY_reaction_ids": icy.reaction_id,
                "strict_rbh_hx_candidates": ";".join(mapped_genes),
                "manual_review_requirement": "reaction-specific function+substrate+domain+localization+gene-model+Boolean review",
                "pfa_pptase_policy": policy,
                "acceptance_state": "manual_review_not_accepted",
            })
            gate_rows.append(row)
            continue

        function_failures: list[str] = []
        function_rows: dict[str, list[dict[str, str]]] = {}
        for gene in mapped_genes:
            strong = [
                item for item in ivs_function.get(ivs.reaction_id, {}).get(gene, [])
                if item["evidence_status"] in {"cross_source_supported", "kofam_only"}
            ]
            if not strong:
                function_failures.append(f"{gene}:no_independent_iVS_leaf_KO_support")
            function_rows[gene] = strong
        if function_failures:
            fail("HX_function_evidence_gate_failed", ";".join(function_failures))
            gate_rows.append(row)
            continue

        eggnog_conflicts = [
            gene for gene in mapped_genes
            if eggnog_requires_downgrade(eggnog_comparison.get(gene, {}))[0]
        ]
        if eggnog_conflicts:
            candidate_id = f"GPR_BSUP_{safe_id(ivs.reaction_id)}"
            for gene in eggnog_conflicts:
                comparison = eggnog_comparison[gene]
                eggnog_conflict_rows.append({
                    "decision_candidate_id": candidate_id,
                    "reaction_id": ivs.reaction_id,
                    "proposed_hx_gpr": proposed_gpr,
                    "hx_gene_id": gene,
                    "consensus_ko_ids": comparison["consensus_ko_ids"],
                    "eggnog_ko_ids": comparison["eggnog_ko_ids"],
                    "comparison_class": comparison["comparison_class"],
                    "independent_resolution": "none; no reaction-specific biochemical or manually curated resolution recorded",
                    "gate_action": "downgrade_entire_GPR_to_unresolved",
                    "evidence_ref": f"{args.eggnog_ko_comparison.relative_to(ROOT)}#{gene}",
                    "acceptance_state": "unresolved_eggnog_disjoint_conflict",
                })
            fail(
                "eggnog_disjoint_KO_conflict",
                ";".join(
                    f"{gene}:consensus={eggnog_comparison[gene]['consensus_ko_ids']},"
                    f"eggnog={eggnog_comparison[gene]['eggnog_ko_ids']}"
                    for gene in eggnog_conflicts
                ),
            )
            gate_rows.append(row)
            continue

        integrity_failures: list[str] = []
        for gene in mapped_genes:
            classification = lipid_integrity.get(gene, {}).get("classification", "")
            if classification in {"likely_truncated", "likely_false_fusion"}:
                integrity_failures.append(f"{gene}:{classification}")
        if integrity_failures:
            fail("gene_model_integrity_gate_failed", ";".join(integrity_failures))
            gate_rows.append(row)
            continue

        localization_failures: list[str] = []
        for gene in mapped_genes:
            conflict, reason = cytosolic_localization_conflict(localization.get(gene, {}))
            if conflict:
                localization_failures.append(f"{gene}:{reason}")
        if localization_failures:
            fail("localization_gate_failed", ";".join(localization_failures))
            gate_rows.append(row)
            continue

        decision_id = f"GPR_BSUP_{safe_id(ivs.reaction_id)}"
        evidence_refs: list[str] = []
        for leaf, gene in sorted(leaf_mapping.items()):
            evidence_refs.extend([
                f"data/processed/hx308/gpr/aurli1_orthology/aurli1_to_hx308_orthology.tsv#{leaf}",
                f"data/processed/hx308/annotation/hx308_gene_ko_consensus.tsv#{gene}",
                f"data/processed/hx308/localization/hx308_localization_topology.tsv#{gene}",
            ])
            ortho = orthology[leaf]
            ko_rows = function_rows[gene]
            local = localization[gene]
            eggnog = eggnog_comparison.get(gene, {})
            leaf_rows.append({
                "decision_id": decision_id,
                "reaction_id": ivs.reaction_id,
                "iCS_reaction_id": ics.reaction_id,
                "iCY_reaction_id": icy.reaction_id,
                "aurli1_leaf_id": leaf,
                "hx_gene_id": gene,
                "orthology_classification": ortho["classification"],
                "reciprocal_best": ortho["reciprocal_best"],
                "pident": ortho["pident"],
                "aurli1_coverage": ortho["aurli1_coverage"],
                "hx_coverage": ortho["hx_coverage"],
                "near_best_hx_count": ortho["near_best_hx_count"],
                "iVS_template_leaf_ids": ";".join(sorted({item["template_leaf_id"] for item in ko_rows})),
                "hx_ko_ids": ";".join(sorted({item["hx_ko_id"] for item in ko_rows})),
                "hx_ko_evidence_statuses": ";".join(sorted({item["evidence_status"] for item in ko_rows})),
                "eggnog_ko_ids": eggnog.get("eggnog_ko_ids", ""),
                "eggnog_shared_ko_ids": eggnog.get("shared_ko_ids", ""),
                "eggnog_comparison_class": eggnog.get("comparison_class", "missing_comparison"),
                "wolf_primary_compartment": local["wolf_primary_compartment"],
                "tmbed_signal_peptide": local["tmbed_signal_peptide"],
                "tmbed_alpha_tm_count": local["tmbed_alpha_tm_count"],
                "tmbed_multipass": local["tmbed_multipass"],
                "integrity_gate": "PASS_no_known_partial_or_fusion_risk",
                "orthology_evidence_ref": f"{args.orthology.relative_to(ROOT)}#{leaf}",
                "function_evidence_ref": f"{args.candidate_ledger.relative_to(ROOT)}#{ivs.reaction_id}:{gene}",
                "localization_evidence_ref": f"{args.localization.relative_to(ROOT)}#{gene}",
                "eggnog_evidence_ref": f"{args.eggnog_ko_comparison.relative_to(ROOT)}#{gene}",
                "acceptance_state": "accepted_B_supported_pending_owner_review",
            })
        decisions.append({
            "decision_id": decision_id,
            "reaction_id": ivs.reaction_id,
            "proposed_gpr": proposed_gpr,
            "acceptance_state": "accepted",
            "evidence_grade": "B_supported",
            "decision_source": "strict_iCS_iCY_consensus_unique_high_coverage_Aurli1_RBH_plus_HX_KO",
            "evidence_refs": ";".join(evidence_refs) + f";reports/hx308-gpr/strict-b-supported/accepted_leaf_evidence.tsv#{decision_id}",
            "curator": "Codex_stage1_evidence_review_pending_owner",
            "notes": (
                f"Hard gates: identity>={thresholds.minimum_identity:g}%;both coverages>="
                f"{thresholds.minimum_query_coverage:g}%;near_best_count=1;unique iCS+iCY topology/leaf set;"
                "exact chemistry anchor+reliable metabolite-ID chemistry;HX iVS-leaf KO support;cytosolic no-strong-conflict;"
                "no known partial/fusion risk;non-lipid only. Requires project-owner and independent review. "
                "eggNOG is not required at this stage; later conflicting eggNOG evidence triggers downgrade/review."
            ),
        })
        row.update({
            "gate_result": "PASS_B_supported",
            "acceptance_state": "accepted",
            "evidence_grade": "B_supported",
        })
        counts["accepted"] += 1
        gate_rows.append(row)

    # Ensure all lipid reactions, including those failing an earlier gate, are represented manually.
    represented_lipid = {str(item["reaction_id"]) for item in lipid_rows}
    for ivs in audits["iVS1191"].reactions:
        manual, reason = requires_manual_lipid_review(
            ivs.reaction_id, ivs.reaction_name, lipid_categories(ivs), (), priority_genes
        )
        if not manual or ivs.reaction_id in represented_lipid:
            continue
        signature = ivs.identifier_signature
        ics = reliable_indexes["iCS1079"].get(signature, [])
        icy = reliable_indexes["iCY1170_DHA"].get(signature, [])
        lipid_rows.append({
            "reaction_id": ivs.reaction_id,
            "reaction_name": ivs.reaction_name,
            "lipid_categories": ";".join(lipid_categories(ivs)),
            "manual_review_reason": reason,
            "template_gpr": ivs.gpr,
            "iCS_reaction_ids": ";".join(item.reaction_id for item in ics),
            "iCY_reaction_ids": ";".join(item.reaction_id for item in icy),
            "strict_rbh_hx_candidates": "",
            "manual_review_requirement": "reaction-specific function+substrate+domain+localization+gene-model+Boolean review",
            "pfa_pptase_policy": (
                "PfaA/PfaB/PfaC product GPR remains separate from A4585 PPTase activation dependency."
                if "PUFA_synthase" in lipid_categories(ivs) else
                "No bulk template transfer; resolve each lipid reaction independently."
            ),
            "acceptance_state": "manual_review_not_accepted",
        })

    decisions.sort(key=lambda item: str(item["reaction_id"]))
    gate_rows.sort(key=lambda item: str(item["reaction_id"]))
    leaf_rows.sort(key=lambda item: (str(item["reaction_id"]), str(item["aurli1_leaf_id"])))
    lipid_rows.sort(key=lambda item: str(item["reaction_id"]))
    eggnog_conflict_rows.sort(key=lambda item: (str(item["reaction_id"]), str(item["hx_gene_id"])))
    write_tsv(args.decisions, DECISION_FIELDS, decisions)
    write_tsv(args.report_dir / "reaction_gate_audit.tsv", AUDIT_FIELDS, gate_rows)
    write_tsv(args.report_dir / "accepted_leaf_evidence.tsv", LEAF_FIELDS, leaf_rows)
    write_tsv(args.report_dir / "lipid_manual_review.tsv", LIPID_FIELDS, lipid_rows)
    write_tsv(args.report_dir / "eggnog_conflict_downgrades.tsv", EGGNOG_CONFLICT_FIELDS, eggnog_conflict_rows)

    accepted_genes = sorted({gene for item in decisions for gene in re.findall(r"A\d+", str(item["proposed_gpr"]))})
    accepted_eggnog_classes = Counter(
        eggnog_comparison.get(gene, {}).get("comparison_class", "missing_comparison")
        for gene in accepted_genes
    )
    build_validation: dict[str, object] = {"status": "not_built_or_not_validated"}
    card_path = args.built_model_dir / "model_card.json"
    provenance_path = args.built_model_dir / "build_provenance.json"
    qa_path = args.built_model_dir / "sbml_roundtrip.json"
    independent_qa_path = args.report_dir / "independent_sbml_roundtrip.json"
    if card_path.exists() and provenance_path.exists() and qa_path.exists():
        card = json.loads(card_path.read_text(encoding="utf-8"))
        provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
        qa = json.loads(qa_path.read_text(encoding="utf-8"))
        current_decision_hash = sha256(args.decisions)
        recorded_decision_hash = provenance.get("inputs", {}).get("accepted_decisions", "")
        build_validation = {
            "status": "PASS_current_inputs" if (
                card.get("structural_qa") == "PASS"
                and qa.get("status") == "PASS"
                and recorded_decision_hash == current_decision_hash
            ) else "STALE_OR_FAILED",
            "model_id": card.get("model_id"),
            "model_sha256": card.get("model_sha256"),
            "accepted_gpr_reactions": card.get("accepted_gpr_reaction_count"),
            "accepted_model_genes": card.get("frozen_gene_set", {}).get("accepted_model_gene_count"),
            "scaffold_reactions": card.get("chemistry_and_compartment_scaffold", {}).get("structure_before_medium", {}).get("reaction_count"),
            "structural_qa": card.get("structural_qa"),
            "decision_hash_current": current_decision_hash,
            "decision_hash_recorded_at_build": recorded_decision_hash,
            "model_card": str(card_path.relative_to(ROOT)),
            "roundtrip_qa": str(qa_path.relative_to(ROOT)),
        }
        if independent_qa_path.exists():
            independent_qa = json.loads(independent_qa_path.read_text(encoding="utf-8"))
            build_validation.update({
                "independent_roundtrip_status": independent_qa.get("status"),
                "independent_roundtrip_model_sha256": independent_qa.get("model_sha256"),
                "independent_roundtrip_matches_model_card": (
                    independent_qa.get("status") == "PASS"
                    and independent_qa.get("model_sha256") == card.get("model_sha256")
                ),
                "independent_roundtrip_qa": str(independent_qa_path.relative_to(ROOT)),
            })
    summary = {
        "scope": "strict B-supported HX-308 GPR decisions on iVS1191 reaction IDs only",
        "scaffold_reactions_audited": len(audits["iVS1191"].reactions),
        "accepted_B_supported_reactions": len(decisions),
        "accepted_unique_HX_genes": len(accepted_genes),
        "accepted_lipid_reactions": 0,
        "manual_lipid_review_rows": len(lipid_rows),
        "eggnog_disjoint_conflict_downgrades": len(eggnog_conflict_rows),
        "accepted_gene_eggnog_comparison_counts": dict(sorted(accepted_eggnog_classes.items())),
        "first_failed_gate_counts": dict(sorted(counts.items())),
        "thresholds": {
            "minimum_identity_pct": thresholds.minimum_identity,
            "minimum_Aurli1_coverage_pct": thresholds.minimum_query_coverage,
            "minimum_HX_coverage_pct": thresholds.minimum_subject_coverage,
            "near_best_hx_count_required": 1,
            "orthology_required": "unique reciprocal best hit",
            "reference_consensus_required": "canonical iCS+iCY Boolean topology and Aurli1 leaf set identical",
            "scaffold_template_conflict_policy": "iVS Boolean shape/leaf count must also match; every template conflict remains unresolved",
            "crosswalk_required": "unique normalized metabolite-ID chemistry with >=1 exact annotated-chemistry pair anchor",
            "functional_support_required": "same HX gene independently supported by an iVS1191 template-leaf KO candidate with KOfam or cross-source support",
            "compartment_policy": "cytosolic-only in automated B-supported set; no SP, multipass, or strong WoLF conflict",
        },
        "curator_label": "Codex_stage1_evidence_review_pending_owner",
        "review_requirement": "Every accepted row remains subject to project-owner decision and independent evidence review before release acceptance.",
        "eggnog_policy": "Exact/partial concordance adds evidence but never expands acceptance. A disjoint KO conflict without independent reaction-specific resolution downgrades the entire proposed GPR to unresolved.",
        "draft_build_validation": build_validation,
        "safety_invariants": [
            "one-way, ambiguous, partial-coverage, EC-only, single-model, and Boolean-conflict evidence never enters accepted GPRs",
            "no lipid reaction is bulk accepted",
            "PfaA/PfaB/PfaC product logic remains separate from A4585 PPTase activation dependency",
        ],
        "input_hashes": {
            **{model_id: sha256(args.model_dir / filename) for model_id, filename in specifications},
            "orthology": sha256(args.orthology),
            "candidate_ledger": sha256(args.candidate_ledger),
            "localization": sha256(args.localization),
            "eggnog_ko_comparison": sha256(args.eggnog_ko_comparison),
            "lipid_priority": sha256(args.lipid_priority),
        },
        "outputs": {
            "builder_input_decisions": str(args.decisions.relative_to(ROOT)),
            "reaction_gate_audit": str((args.report_dir / "reaction_gate_audit.tsv").relative_to(ROOT)),
            "accepted_leaf_evidence": str((args.report_dir / "accepted_leaf_evidence.tsv").relative_to(ROOT)),
            "lipid_manual_review": str((args.report_dir / "lipid_manual_review.tsv").relative_to(ROOT)),
            "eggnog_conflict_downgrades": str((args.report_dir / "eggnog_conflict_downgrades.tsv").relative_to(ROOT)),
        },
    }
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    build_text = (
        f"The real draft `{build_validation.get('model_id')}` was built with {build_validation.get('accepted_gpr_reactions')} "
        f"accepted GPR reactions and passed structural QA; current-input validation is `{build_validation.get('status')}`.\n\n"
        if build_validation.get("status") != "not_built_or_not_validated" else
        "No current-input draft build was detected when this report was generated.\n\n"
    )
    (args.report_dir / "README.md").write_text(
        "# Strict B-supported GPR decisions\n\n"
        "This is a specificity-first Stage-1 decision layer on iVS1191 reaction IDs. Accepted rows passed unique "
        "three-model chemistry mapping, identical iCS/iCY Boolean topology and leaves, unique high-coverage RBH, "
        "independent HX KO support, cytosolic localization conflict checks, and gene-integrity checks.\n\n"
        "No lipid reaction is bulk accepted. PUFA/FAS/ELO/DES/TAG/phospholipid/lipolysis/beta-oxidation and broader "
        "lipid-name matches remain in `lipid_manual_review.tsv`; PfaABC product logic remains separate from PPTase.\n\n"
        "`accepted` means eligible for this draft builder only. Every row is labelled "
        "`Codex_stage1_evidence_review_pending_owner` and still requires the project owner's decision plus independent "
        "review before release acceptance. Exact/partial eggNOG agreement adds evidence only; an unresolved disjoint "
        "KO conflict downgrades the whole proposed GPR.\n\n"
        + build_text,
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
