#!/usr/bin/env python3
"""Derive comprehensive, reaction-level GPR decisions on the iVS scaffold.

This layer deliberately relaxes the former strict screening policy without
relaxing reaction identity, compartment or Boolean logic.  Partial/fusion and
other gene-model risks can be accepted as parent-gene GSMM leaves when the
catalytic function is supported; such genes are marked unsuitable for enzyme
constraint parameterisation until their model is resolved.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.annotation.interpro_rescue import reaction_domain_match  # noqa: E402
from gsmm.gpr.expanded_acceptance import gpr_to_dnf_branches, render_dnf  # noqa: E402


DECISION_FIELDS = (
    "decision_id", "reaction_id", "proposed_gpr", "acceptance_state", "evidence_grade",
    "decision_source", "evidence_refs", "curator", "notes",
)
LEAF_AUDIT_FIELDS = (
    "reaction_id", "reaction_name", "template_leaf_id", "hx_gene_id", "accepted_for_leaf",
    "ko_ids", "ko_statuses", "independent_evidence", "independent_evidence_count",
    "eggnog_class", "rbh_convergence", "swissprot_class", "swissprot_function_match",
    "interpro_function_match", "localization_gate", "gene_model_risk", "hard_exclusion",
    "enzyme_constraint_ready", "reason",
)
REACTION_AUDIT_FIELDS = (
    "reaction_id", "reaction_name", "template_gpr", "expanded_gpr", "comprehensive_gpr",
    "decision_action", "complete_template_branches", "new_hx_genes", "all_hx_genes",
    "gene_model_risk_genes", "enzyme_constraint_not_ready_genes", "manual_interpro_verdict",
    "lipid_adjudication_excluded", "reason",
)
GENE_READY_FIELDS = (
    "gene_id", "accepted_reaction_ids", "accepted_reaction_count", "gene_model_risk",
    "sequence_available", "compartment_supported", "gpr_accepted", "enzyme_constraint_ready",
    "reason",
)
SCAFFOLD_GENE_AUDIT_FIELDS = (
    "gene_id", "template_candidate_reactions", "template_candidate_models", "evidence_dimensions",
    "leaf_candidate_pairs", "accepted_leaf_pairs", "comprehensive_accepted_reactions",
    "comprehensive_status", "unresolved_reasons", "gene_model_risk",
    "enzyme_constraint_ready", "reason",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def split_ids(value: str) -> set[str]:
    return {item for item in re.split(r"[;,|]", value or "") if item and item != "-"}


def genes_in_rule(rule: str) -> set[str]:
    return set(re.findall(r"\bA\d+\b", rule or ""))


def localization_passed(label: str) -> bool:
    return label == "cytosolic_no_strong_conflict" or label.startswith("positive_") or label == "extracellular_plus_signal_peptide"


def gene_risks(
    row: dict[str, str], gene: str, localization: dict[str, dict[str, str]],
    gene_audit: dict[str, dict[str, str]],
) -> set[str]:
    risks: set[str] = set()
    if row.get("swissprot_evidence_class") == "partial_fragment_or_fusion_candidate":
        risks.add("swissprot_partial_fragment_or_fusion")
    loc = localization.get(gene, {})
    if int(loc.get("protein_length") or 0) >= 2000 or loc.get("tmbed_chunked") == "true":
        risks.add("giant_or_chunked_protein")
    classification = gene_audit.get(gene, {}).get("classification", "")
    if classification in {"likely_truncated_gene_model", "likely_false_fusion", "likely_truncated"}:
        risks.add(classification)
    return risks


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--expanded", type=Path, default=ROOT / "config/hx308_stage1_expanded_gpr_decisions.tsv")
    parser.add_argument("--leaf-evidence", type=Path, default=ROOT / "reports/hx308-gpr/expanded-b-supported/leaf_evidence.tsv")
    parser.add_argument("--reaction-audit", type=Path, default=ROOT / "reports/hx308-gpr/expanded-b-supported/reaction_gate_audit.tsv")
    parser.add_argument("--interpro", type=Path, default=ROOT / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv")
    parser.add_argument("--swissprot", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv")
    parser.add_argument("--localization", type=Path, default=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv")
    parser.add_argument("--normalized", type=Path, default=ROOT / "data/interim/hx308/annotation/hx308_annotation_evidence.tsv")
    parser.add_argument("--gene-audit", type=Path, default=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    parser.add_argument("--lipid-overrides", type=Path, default=ROOT / "config/hx308_stage1_lipid_overrides.tsv")
    parser.add_argument("--manual-interpro", type=Path, default=ROOT / "config/hx308_interpro_rescue_manual_adjudications.tsv")
    parser.add_argument("--candidate-universe", type=Path, default=ROOT / "reports/hx308-gpr/interpro-rescue/metabolic_candidate_universe.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "config/comprehensive_scaffold_gpr_decisions.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/comprehensive-scaffold")
    parser.add_argument("--built-model-dir", type=Path, default=ROOT / "data/processed/hx308/model/stage1_comprehensive_scaffold_v3")
    args = parser.parse_args()

    expanded_rows = read_tsv(args.expanded)
    expanded = {row["reaction_id"]: row for row in expanded_rows}
    reaction_rows = read_tsv(args.reaction_audit)
    reactions = {row["reaction_id"]: row for row in reaction_rows}
    leaf_rows = read_tsv(args.leaf_evidence)
    interpro = {row["gene_id"]: row for row in read_tsv(args.interpro)}
    swiss = {row["gene_id"]: row for row in read_tsv(args.swissprot)}
    localization = {row["gene_id"]: row for row in read_tsv(args.localization)}
    normalized = {row["gene_id"]: row for row in read_tsv(args.normalized)}
    gene_audit = {row["gene_id"]: row for row in read_tsv(args.gene_audit)}
    lipid_rows = read_tsv(args.lipid_overrides)
    lipid_reactions = {row["reaction_id"] for row in lipid_rows}
    manual_rows = read_tsv(args.manual_interpro)
    manual = {row["reaction_id"]: row for row in manual_rows}
    candidate_universe = read_tsv(args.candidate_universe)

    if len(manual) != 15 or any(row["verdict"] not in {"accepted", "unresolved", "rejected"} for row in manual_rows):
        raise ValueError("The 15 InterPro proposals require one explicit valid manual verdict each")
    if set(manual) & lipid_reactions:
        raise ValueError("Manual InterPro adjudication overlaps the frozen lipid set")
    leaf_audit: list[dict[str, object]] = []
    accepted_by_leaf: dict[tuple[str, str], set[str]] = defaultdict(set)
    risk_by_gene: dict[str, set[str]] = defaultdict(set)
    ready_by_gene: dict[str, bool] = {}
    evidence_by_leaf_gene: dict[tuple[str, str, str], set[str]] = {}

    for row in leaf_rows:
        reaction = row["reaction_id"]
        gene = row["hx_gene_id"]
        leaf = row["template_leaf_id"]
        if not gene:
            continue
        reaction_name = reactions[reaction]["reaction_name"]
        hx_kos = split_ids(row["hx_ko_ids"])
        shared_egg = split_ids(row["eggnog_shared_ko_ids"])
        egg_ok = row["eggnog_comparison_class"] in {"exact_concordance", "partial_concordance"} and bool(hx_kos & shared_egg)
        rbh_ok = row["aurli_rbh_convergence"] == "true"
        ip = interpro.get(gene, {})
        ip_descriptions = split_ids(ip.get("catalytic_descriptions", "")) | split_ids(ip.get("transport_descriptions", ""))
        ip_ok, ip_reason = reaction_domain_match(reaction_name, ip_descriptions)
        swiss_title = swiss.get(gene, {}).get("swissprot_title", "")
        swiss_ok, swiss_reason = reaction_domain_match(reaction_name, [swiss_title])
        swiss_quality = row["swissprot_evidence_class"] in {"strong_full_like", "remote_full_length_candidate"}
        evidence = set()
        if egg_ok:
            evidence.add("independent_eggNOG_KO_concordance")
        if rbh_ok:
            evidence.add("dual_near_relative_RBH_convergence")
        if ip_ok:
            evidence.add("reaction_specific_InterPro_architecture")
        if swiss_ok:
            evidence.add("reaction_specific_reviewed_homology")
        elif swiss_quality:
            evidence.add("full_length_reviewed_homology")

        risks = gene_risks(row, gene, localization, gene_audit)
        hard = []
        if gene == "A6800" or normalized.get(gene, {}).get("excluded_from_metabolic_gpr") == "true":
            hard.append("explicit_genome_intake_exclusion")
        if reaction in lipid_reactions:
            hard.append("frozen_lipid_manual_adjudication")
        if not hx_kos:
            hard.append("no_reaction_leaf_KO_mapping")
        if not localization_passed(row["localization_gate"]):
            hard.append("reaction_compartment_not_supported")
        domain_audit = gene_audit.get(gene, {}).get("domain_evidence", "").casefold()
        explicit_domain_absence = ("missing" in domain_audit or "absent" in domain_audit) and not ip_ok
        if explicit_domain_absence:
            hard.append("explicit_required_catalytic_domain_absence")

        supplier_only = split_ids(row["hx_ko_statuses"]) == {"supplier_only_unconfirmed_by_kofam"}
        disjoint = row["eggnog_comparison_class"] == "disjoint_conflict"
        independent_count = len(evidence)
        support_pass = independent_count >= 1
        if supplier_only and not (rbh_ok or ip_ok or swiss_ok):
            support_pass = False
        if disjoint and sum((rbh_ok, ip_ok, swiss_ok)) < 2:
            support_pass = False
        accepted = not hard and support_pass
        if accepted:
            accepted_by_leaf[(reaction, leaf)].add(gene)
            risk_by_gene[gene].update(risks)
            ready_by_gene[gene] = not risks
            reason = (
                "Accepted parent gene for this template leaf: reaction-specific KO plus "
                + ", ".join(sorted(evidence))
                + "; compartment supported"
            )
        elif hard:
            reason = "Excluded: " + ", ".join(hard)
        else:
            reason = "Unresolved: reaction-leaf KO lacks an adequate independent functional dimension"
        evidence_by_leaf_gene[(reaction, leaf, gene)] = evidence
        leaf_audit.append({
            "reaction_id": reaction, "reaction_name": reaction_name, "template_leaf_id": leaf,
            "hx_gene_id": gene, "accepted_for_leaf": str(accepted).lower(),
            "ko_ids": ";".join(sorted(hx_kos)), "ko_statuses": row["hx_ko_statuses"],
            "independent_evidence": ";".join(sorted(evidence)), "independent_evidence_count": independent_count,
            "eggnog_class": row["eggnog_comparison_class"], "rbh_convergence": str(rbh_ok).lower(),
            "swissprot_class": row["swissprot_evidence_class"],
            "swissprot_function_match": f"{str(swiss_ok).lower()}:{swiss_reason}",
            "interpro_function_match": f"{str(ip_ok).lower()}:{ip_reason}",
            "localization_gate": row["localization_gate"], "gene_model_risk": ";".join(sorted(risks)),
            "hard_exclusion": ";".join(hard), "enzyme_constraint_ready": str(accepted and not risks).lower(),
            "reason": reason,
        })

    decisions: list[dict[str, str]] = []
    reaction_audit: list[dict[str, object]] = []
    accepted_reactions_by_gene: dict[str, set[str]] = defaultdict(set)
    counts: Counter[str] = Counter()

    for reaction_row in reaction_rows:
        reaction = reaction_row["reaction_id"]
        reaction_name = reaction_row["reaction_name"]
        template_gpr = reaction_row["template_gpr"]
        old = expanded.get(reaction)
        old_gpr = old["proposed_gpr"] if old else ""
        lipid_excluded = reaction in lipid_reactions
        complete_branches: list[list[str]] = []
        if template_gpr and not lipid_excluded:
            for branch in gpr_to_dnf_branches(template_gpr):
                candidate_sets = [sorted(accepted_by_leaf.get((reaction, leaf), set())) for leaf in sorted(branch)]
                if candidate_sets and all(candidate_sets):
                    # Distinct template leaves in an AND must remain distinct HX
                    # gene leaves. A single HX gene cannot silently satisfy two
                    # complex subunits unless a separately curated fusion rule
                    # exists (none is inferred in this automatic layer).
                    products = [
                        product for product in itertools.product(*candidate_sets)
                        if len(set(product)) == len(product)
                    ]
                    if len(products) > 10000:
                        raise ValueError(f"Boolean expansion unexpectedly exceeds 10,000 branches for {reaction}")
                    complete_branches.extend([list(product) for product in products])
        old_branches = gpr_to_dnf_branches(old_gpr) if old_gpr else []
        broad_gpr = render_dnf([*old_branches, *complete_branches])
        manual_row = manual.get(reaction)
        manual_verdict = ""
        if manual_row:
            manual_verdict = manual_row["verdict"]
            if manual_verdict == "accepted":
                broad_gpr = manual_row["proposed_gpr"]
                for gene in genes_in_rule(broad_gpr):
                    risk = split_ids(manual_row["gene_model_risk"]) - {"none"}
                    risk_by_gene[gene].update(risk)
                    ready_by_gene[gene] = manual_row["enzyme_constraint_ready"] == "true"

        if lipid_excluded:
            action = "excluded_frozen_lipid_adjudication"
            reason = "Reaction belongs to the independent 266-row lipid adjudication set; no decision changed here."
            counts[action] += 1
        elif not broad_gpr:
            action = "unresolved_no_complete_supported_branch"
            reason = "No complete original Boolean branch has supported HX leaves under the comprehensive B gate."
            counts[action] += 1
        else:
            old_branch_set = set(gpr_to_dnf_branches(old_gpr)) if old_gpr else set()
            new_branch_set = set(gpr_to_dnf_branches(broad_gpr))
            if manual_row and manual_verdict == "accepted":
                action = "accepted_manual_InterPro_reaction_adjudication"
                decision_source = "manual_reaction_adjudication_of_InterPro_rescue_proposal"
                reason = manual_row["reaction_level_reason"]
            elif old_gpr and new_branch_set == old_branch_set:
                action = "accepted_expanded_carry_forward"
                decision_source = old["decision_source"]
                reason = "Existing expanded B-supported decision carried forward unchanged."
            elif old_gpr:
                action = "accepted_expanded_plus_supported_isoenzyme_or_branch"
                decision_source = "comprehensive_KO_orthology_domain_compartment_AST_adjudication"
                reason = "Existing accepted branches retained; additional complete original branches or independently supported isoenzymes added."
            else:
                action = "accepted_new_comprehensive_B"
                decision_source = "comprehensive_KO_orthology_domain_compartment_AST_adjudication"
                reason = "At least one complete original Boolean branch is supported; each leaf retains independent functional and compartment evidence."
            counts[action] += 1
            final_genes = genes_in_rule(broad_gpr)
            for gene in final_genes:
                accepted_reactions_by_gene[gene].add(reaction)
                ready_by_gene.setdefault(gene, not risk_by_gene.get(gene))
            risk_genes = sorted(gene for gene in final_genes if risk_by_gene.get(gene))
            not_ready = sorted(gene for gene in final_genes if not ready_by_gene.get(gene, False))
            refs = [
                f"reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv#{reaction}",
                f"reports/hx308-gpr/comprehensive-scaffold/reaction_decision_audit.tsv#{reaction}",
            ]
            if manual_row:
                refs.append(f"config/hx308_interpro_rescue_manual_adjudications.tsv#{reaction}")
            decisions.append({
                "decision_id": f"GPR_COMP_{reaction}", "reaction_id": reaction,
                "proposed_gpr": broad_gpr, "acceptance_state": "accepted", "evidence_grade": "B_supported",
                "decision_source": decision_source, "evidence_refs": ";".join(refs),
                "curator": "Codex_reaction_level_comprehensive_evidence_adjudication",
                "notes": (
                    f"{reason} Parent gene IDs are used for GSMM GPRs. gene_model_risk_genes="
                    f"{','.join(risk_genes) or 'none'}; enzyme_constraint_ready=false for="
                    f"{','.join(not_ready) or 'none'}; original template AST preserved for automatically derived branches."
                ),
            })

        final_gpr = broad_gpr if not lipid_excluded else ""
        final_genes = genes_in_rule(final_gpr)
        old_genes = genes_in_rule(old_gpr)
        reaction_audit.append({
            "reaction_id": reaction, "reaction_name": reaction_name, "template_gpr": template_gpr,
            "expanded_gpr": old_gpr, "comprehensive_gpr": final_gpr, "decision_action": action,
            "complete_template_branches": len(complete_branches),
            "new_hx_genes": ";".join(sorted(final_genes - old_genes)),
            "all_hx_genes": ";".join(sorted(final_genes)),
            "gene_model_risk_genes": ";".join(sorted(gene for gene in final_genes if risk_by_gene.get(gene))),
            "enzyme_constraint_not_ready_genes": ";".join(sorted(gene for gene in final_genes if not ready_by_gene.get(gene, False))),
            "manual_interpro_verdict": manual_verdict, "lipid_adjudication_excluded": str(lipid_excluded).lower(),
            "reason": reason,
        })

    decisions.sort(key=lambda row: row["reaction_id"])
    leaf_audit.sort(key=lambda row: (str(row["reaction_id"]), str(row["template_leaf_id"]), str(row["hx_gene_id"])))
    reaction_audit.sort(key=lambda row: str(row["reaction_id"]))
    if len({row["reaction_id"] for row in decisions}) != len(decisions):
        raise ValueError("Duplicate comprehensive reaction decision")
    if set(row["reaction_id"] for row in decisions) & lipid_reactions:
        raise ValueError("A lipid-adjudication reaction entered comprehensive non-lipid decisions")
    for row in expanded_rows:
        final = next((item for item in decisions if item["reaction_id"] == row["reaction_id"]), None)
        if not final:
            raise ValueError(f"Expanded accepted reaction was lost: {row['reaction_id']}")
        if not set(gpr_to_dnf_branches(row["proposed_gpr"])) <= set(gpr_to_dnf_branches(final["proposed_gpr"])):
            raise ValueError(f"Expanded supported branch was lost: {row['reaction_id']}")

    gene_ready_rows: list[dict[str, object]] = []
    for gene, reaction_ids in sorted(accepted_reactions_by_gene.items()):
        risks = sorted(risk_by_gene.get(gene, set()))
        ready = ready_by_gene.get(gene, not risks)
        gene_ready_rows.append({
            "gene_id": gene, "accepted_reaction_ids": ";".join(sorted(reaction_ids)),
            "accepted_reaction_count": len(reaction_ids), "gene_model_risk": ";".join(risks),
            "sequence_available": "true", "compartment_supported": "true", "gpr_accepted": "true",
            "enzyme_constraint_ready": str(ready).lower(),
            "reason": "Ready for parameter collection" if ready else "GSMM GPR accepted, but gene-model/domain risk blocks enzyme-constraint parameterisation",
        })

    # Close the accounting loop on every gene that the full-proteome universe
    # placed on the reference scaffold but that was not accepted before this
    # comprehensive pass. Some lack an iVS leaf-resolved functional mapping;
    # those remain explicit unresolved candidates rather than disappearing.
    scaffold_unresolved = [
        row for row in candidate_universe
        if row["reference_partition"] == "reference_scaffold_candidate_unaccepted"
    ]
    if len(scaffold_unresolved) != 1250:
        raise ValueError(f"Expected 1,250 unresolved reference-scaffold genes, observed {len(scaffold_unresolved)}")
    leaf_audit_by_gene: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in leaf_audit:
        leaf_audit_by_gene[str(row["hx_gene_id"])].append(row)
    scaffold_gene_audit: list[dict[str, object]] = []
    for universe_row in sorted(scaffold_unresolved, key=lambda row: row["gene_id"]):
        gene = universe_row["gene_id"]
        gene_leaf_rows = leaf_audit_by_gene.get(gene, [])
        accepted_pairs = [row for row in gene_leaf_rows if row["accepted_for_leaf"] == "true"]
        accepted_reactions = sorted(accepted_reactions_by_gene.get(gene, set()))
        unresolved_reasons = sorted({
            str(row["reason"]) for row in gene_leaf_rows if row["accepted_for_leaf"] != "true"
        })
        risks = sorted(risk_by_gene.get(gene, set()))
        if accepted_reactions:
            status = "accepted_in_comprehensive_scaffold"
            reason = "At least one reaction has a complete supported Boolean branch containing this gene."
        elif gene_leaf_rows:
            status = "unresolved_after_leaf_level_adjudication"
            reason = "Candidate was checked against explicit iVS leaves but failed function, compartment or complete-branch requirements."
            if not unresolved_reasons:
                unresolved_reasons.append("supported_leaf_did_not_complete_every_required_AND_leaf")
        else:
            status = "unresolved_no_iVS_leaf_resolved_mapping"
            reason = "Reference candidate exists through cluster/orthology evidence, but no reaction-specific iVS leaf mapping supports a GPR substitution."
            unresolved_reasons.append("no_reaction_specific_iVS_leaf_mapping")
        scaffold_gene_audit.append({
            "gene_id": gene,
            "template_candidate_reactions": universe_row["template_candidate_reactions"],
            "template_candidate_models": universe_row["template_candidate_models"],
            "evidence_dimensions": universe_row["evidence_dimensions"],
            "leaf_candidate_pairs": len({(row["reaction_id"], row["template_leaf_id"]) for row in gene_leaf_rows}),
            "accepted_leaf_pairs": len({(row["reaction_id"], row["template_leaf_id"]) for row in accepted_pairs}),
            "comprehensive_accepted_reactions": ";".join(accepted_reactions),
            "comprehensive_status": status, "unresolved_reasons": " | ".join(unresolved_reasons),
            "gene_model_risk": ";".join(risks),
            "enzyme_constraint_ready": str(bool(accepted_reactions) and ready_by_gene.get(gene, False)).lower(),
            "reason": reason,
        })

    write_tsv(args.output, decisions, DECISION_FIELDS)
    write_tsv(args.report_dir / "leaf_evidence_audit.tsv", leaf_audit, LEAF_AUDIT_FIELDS)
    write_tsv(args.report_dir / "reaction_decision_audit.tsv", reaction_audit, REACTION_AUDIT_FIELDS)
    write_tsv(args.report_dir / "gene_enzyme_constraint_readiness.tsv", gene_ready_rows, GENE_READY_FIELDS)
    write_tsv(args.report_dir / "reference_scaffold_1250_gene_audit.tsv", scaffold_gene_audit, SCAFFOLD_GENE_AUDIT_FIELDS)

    build_validation: dict[str, object] = {"status": "not_built_or_not_validated"}
    card_path = args.built_model_dir / "model_card.json"
    provenance_path = args.built_model_dir / "build_provenance.json"
    roundtrip_path = args.built_model_dir / "sbml_roundtrip.json"
    if card_path.exists() and provenance_path.exists() and roundtrip_path.exists():
        card = json.loads(card_path.read_text(encoding="utf-8"))
        provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
        roundtrip = json.loads(roundtrip_path.read_text(encoding="utf-8"))
        current_hash = sha256(args.output)
        build_validation = {
            "status": "PASS_current_inputs" if (
                card.get("structural_qa") == "PASS"
                and roundtrip.get("status") == "PASS"
                and provenance.get("inputs", {}).get("accepted_decisions") == current_hash
            ) else "STALE_OR_FAILED",
            "model_id": card.get("model_id"),
            "model_sha256": card.get("model_sha256"),
            "accepted_GPR_reactions_including_lipid": card.get("accepted_gpr_reaction_count"),
            "structural_qa": card.get("structural_qa"), "roundtrip": roundtrip.get("status"),
            "decision_hash_current": current_hash,
            "decision_hash_at_build": provenance.get("inputs", {}).get("accepted_decisions"),
        }

    comprehensive_genes = {gene for row in decisions for gene in genes_in_rule(row["proposed_gpr"])}
    expanded_genes = {gene for row in expanded_rows for gene in genes_in_rule(row["proposed_gpr"])}
    summary = {
        "scope": "comprehensive non-lipid GPR adjudication on unchanged iVS1191 chemistry",
        "expanded_reactions_carried_or_broadened": len(expanded_rows),
        "comprehensive_accepted_reactions": len(decisions),
        "new_reactions_beyond_expanded": len(decisions) - len(expanded_rows),
        "comprehensive_unique_genes": len(comprehensive_genes),
        "new_genes_beyond_expanded": len(comprehensive_genes - expanded_genes),
        "reference_scaffold_unresolved_genes_audited": len(scaffold_gene_audit),
        "reference_scaffold_genes_accepted_in_comprehensive": sum(row["comprehensive_status"] == "accepted_in_comprehensive_scaffold" for row in scaffold_gene_audit),
        "reference_scaffold_genes_remaining_unresolved": sum(row["comprehensive_status"] != "accepted_in_comprehensive_scaffold" for row in scaffold_gene_audit),
        "reference_scaffold_gene_status_counts": dict(sorted(Counter(str(row["comprehensive_status"]) for row in scaffold_gene_audit).items())),
        "decision_action_counts": dict(sorted(counts.items())),
        "accepted_leaf_gene_pairs": sum(row["accepted_for_leaf"] == "true" for row in leaf_audit),
        "accepted_leaf_unique_genes": len({row["hx_gene_id"] for row in leaf_audit if row["accepted_for_leaf"] == "true"}),
        "manual_interpro_proposals": len(manual_rows),
        "manual_interpro_accepted": sum(row["verdict"] == "accepted" for row in manual_rows),
        "lipid_reactions_untouched": len(lipid_reactions),
        "lipid_accepted_overrides_untouched": sum(row["acceptance_state"] == "accepted" for row in lipid_rows),
        "genes_enzyme_constraint_ready": sum(row["enzyme_constraint_ready"] == "true" for row in gene_ready_rows),
        "genes_gsmm_accepted_but_enzyme_constraint_not_ready": sum(row["enzyme_constraint_ready"] == "false" for row in gene_ready_rows),
        "build_validation": build_validation,
        "policy": {
            "function": "reaction-leaf KO plus at least one independent eggNOG, near-relative RBH, reviewed full-length homology, reaction-specific reviewed homology or reaction-specific InterPro dimension",
            "paralogs": "multiple candidates become OR only when every gene independently passes the same leaf function and compartment gate",
            "complexes": "original GPR is parsed to DNF; every AND leaf must pass before that branch is retained",
            "gene_model_risk": "partial/fusion, giant or known risky parent genes may enter GSMM when catalytic function is intact, but enzyme_constraint_ready is false",
            "hard_exclusions": "A6800, explicit genome-intake exclusions, explicit required catalytic-domain absence, compartment conflict and frozen lipid adjudications",
        },
        "input_hashes": {
            "expanded": sha256(args.expanded), "leaf_evidence": sha256(args.leaf_evidence),
            "reaction_audit": sha256(args.reaction_audit), "interpro": sha256(args.interpro),
            "swissprot": sha256(args.swissprot), "localization": sha256(args.localization),
            "normalized": sha256(args.normalized), "gene_audit": sha256(args.gene_audit),
            "lipid_overrides": sha256(args.lipid_overrides), "manual_interpro": sha256(args.manual_interpro),
            "candidate_universe": sha256(args.candidate_universe),
        },
        "outputs": {
            "comprehensive_decisions": str(args.output.relative_to(ROOT)),
            "leaf_evidence_audit": str((args.report_dir / "leaf_evidence_audit.tsv").relative_to(ROOT)),
            "reaction_decision_audit": str((args.report_dir / "reaction_decision_audit.tsv").relative_to(ROOT)),
            "gene_enzyme_constraint_readiness": str((args.report_dir / "gene_enzyme_constraint_readiness.tsv").relative_to(ROOT)),
            "reference_scaffold_1250_gene_audit": str((args.report_dir / "reference_scaffold_1250_gene_audit.tsv").relative_to(ROOT)),
        },
    }
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.report_dir / "README.md").write_text(
        "# Comprehensive HX-308 scaffold GPR adjudication\n\n"
        f"The independent comprehensive layer contains **{len(decisions)} accepted non-lipid reaction GPRs** "
        f"and **{len(comprehensive_genes)} HX genes**, adding **{len(decisions) - len(expanded_rows)} reactions** "
        f"and **{len(comprehensive_genes - expanded_genes)} genes** beyond the earlier expanded layer.\n\n"
        f"All **{len(scaffold_gene_audit)} previously unresolved reference-scaffold genes** were accounted for: "
        f"**{sum(row['comprehensive_status'] == 'accepted_in_comprehensive_scaffold' for row in scaffold_gene_audit)}** "
        "now enter at least one complete GPR, while the remainder retain explicit leaf-level or missing-leaf reasons.\n\n"
        f"All 15 InterPro rescue proposals received explicit reaction-level verdicts; "
        f"**{sum(row['verdict'] == 'accepted' for row in manual_rows)} were accepted**. Partial/fusion or other "
        "gene-model risks are no longer automatic GSMM exclusions. Parent IDs remain in GPRs, while "
        f"**{sum(row['enzyme_constraint_ready'] == 'false' for row in gene_ready_rows)} accepted genes** are marked "
        "not ready for enzyme-constraint parameterisation.\n\n"
        f"The separate lipid adjudication was not modified: all **{len(lipid_reactions)} reviewed lipid reactions**, "
        f"including **{sum(row['acceptance_state'] == 'accepted' for row in lipid_rows)} accepted overrides**, remain external to this file.\n"
        f"\nAn independent Stage-1 build using this file plus the unchanged lipid overrides contains "
        f"**{build_validation.get('accepted_GPR_reactions_including_lipid', 'unknown')} GPR reactions**; "
        f"structural validation is **{build_validation.get('status')}**.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
