#!/usr/bin/env python3
"""Derive an expanded, Boolean-safe B-supported HX-308 GPR layer."""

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

from gsmm.gpr.expanded_acceptance import (  # noqa: E402
    choose_leaf_candidate,
    gpr_to_dnf_branches,
    localization_compatible,
    render_dnf,
)
from gsmm.gpr.multimodel import lipid_categories, parse_sbml_templates  # noqa: E402
from gsmm.gpr.strict_acceptance import requires_manual_lipid_review, strict_rbh_pass, StrictThresholds  # noqa: E402


DECISION_FIELDS = (
    "decision_id", "reaction_id", "proposed_gpr", "acceptance_state", "evidence_grade",
    "decision_source", "evidence_refs", "curator", "notes",
)
LEAF_FIELDS = (
    "reaction_id", "template_leaf_id", "hx_gene_id", "candidate_selected", "selection_path",
    "hx_ko_ids", "hx_ko_statuses", "aurli1_leaf_ids", "aurli_rbh_convergence",
    "eggnog_comparison_class", "eggnog_shared_ko_ids", "swissprot_evidence_class",
    "swissprot_accession", "reaction_compartments", "localization_gate", "integrity_gate",
    "ambiguity_gate", "failure_reasons", "evidence_refs",
)
BRANCH_FIELDS = (
    "reaction_id", "template_gpr", "branch_index", "template_branch", "mapped_hx_branch",
    "complete", "missing_or_failed_leaves", "branch_action", "acceptance_state",
)
AUDIT_FIELDS = (
    "reaction_id", "reaction_name", "template_gpr", "boolean_branch_count", "complete_branch_count",
    "accepted_hx_gpr", "strict_carried_forward", "lipid_manual_gate", "reaction_compartments",
    "first_failed_gate", "failure_detail", "acceptance_state", "evidence_grade",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, object]]) -> None:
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
    return {item for item in re.split(r"[;,]", value) if item and item != "-"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ivs", type=Path, default=ROOT / "data/external/hx308/reference_models/models/iVS1191.xml")
    parser.add_argument("--strict", type=Path, default=ROOT / "config/hx308_stage1_accepted_gpr_decisions.tsv")
    parser.add_argument("--candidate-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv")
    parser.add_argument("--orthology", type=Path, default=ROOT / "data/processed/hx308/gpr/aurli1_orthology/aurli1_to_hx308_orthology.tsv")
    parser.add_argument("--eggnog-comparison", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv")
    parser.add_argument("--swissprot", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv")
    parser.add_argument("--localization", type=Path, default=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv")
    parser.add_argument("--gene-audit", type=Path, default=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    parser.add_argument("--lipid-priority", type=Path, default=ROOT / "config/hx308_lipid_priority_genes.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "config/hx308_stage1_expanded_gpr_decisions.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/expanded-b-supported")
    parser.add_argument("--built-model-dir", type=Path, default=ROOT / "data/processed/hx308/model/stage1_expanded_b_supported")
    args = parser.parse_args()

    audit = parse_sbml_templates(args.ivs, "iVS1191")
    strict_rows = read_tsv(args.strict)
    strict_by_reaction = {row["reaction_id"]: row for row in strict_rows}
    ledger = read_tsv(args.candidate_ledger)
    orthology = {row["aurli1_gene_id"]: row for row in read_tsv(args.orthology)}
    eggnog = {row["gene_id"]: row for row in read_tsv(args.eggnog_comparison)}
    swiss = {row["gene_id"]: row for row in read_tsv(args.swissprot)}
    localization = {row["gene_id"]: row for row in read_tsv(args.localization)}
    gene_audit = {row["gene_id"]: row for row in read_tsv(args.gene_audit)}
    priority_genes = {row["gene_id"] for row in read_tsv(args.lipid_priority)}
    thresholds = StrictThresholds()

    by_reaction_leaf: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    cluster_aurli_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    reaction_clusters: dict[str, set[str]] = defaultdict(set)
    for row in ledger:
        if row["mapping_basis"] == "Aurli1_direct_RBH_candidate":
            cluster_aurli_rows[row["reaction_cluster_id"]].append(row)
        if row["template_model"] == "iVS1191":
            reaction_clusters[row["template_reaction_id"]].add(row["reaction_cluster_id"])
            if row["mapping_basis"] == "iVS1191_leaf_shared_KO_candidate":
                by_reaction_leaf[(row["template_reaction_id"], row["template_leaf_id"])].append(row)

    leaf_rows: list[dict[str, object]] = []
    branch_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    incremental: list[dict[str, str]] = []
    counts: Counter[str] = Counter()
    leaf_outcome_counts: Counter[str] = Counter()

    for reaction in audit.reactions:
        base_audit: dict[str, object] = {
            "reaction_id": reaction.reaction_id, "reaction_name": reaction.reaction_name,
            "template_gpr": reaction.gpr, "boolean_branch_count": 0, "complete_branch_count": 0,
            "accepted_hx_gpr": "", "strict_carried_forward": "false", "lipid_manual_gate": "false",
            "reaction_compartments": ";".join(reaction.compartments), "first_failed_gate": "",
            "failure_detail": "", "acceptance_state": "unresolved", "evidence_grade": "C_candidate",
        }
        if reaction.reaction_id in strict_by_reaction:
            base_audit.update({
                "accepted_hx_gpr": strict_by_reaction[reaction.reaction_id]["proposed_gpr"],
                "strict_carried_forward": "true", "acceptance_state": "accepted_strict_carry_forward",
                "evidence_grade": strict_by_reaction[reaction.reaction_id]["evidence_grade"],
            })
            counts["strict_carry_forward"] += 1
            audit_rows.append(base_audit)
            continue
        if not reaction.gpr:
            base_audit.update({"first_failed_gate": "template_gpr_missing", "failure_detail": "iVS1191 reaction has no GPR"})
            counts["template_gpr_missing"] += 1
            audit_rows.append(base_audit)
            continue
        manual_lipid, lipid_reason = requires_manual_lipid_review(
            reaction.reaction_id, reaction.reaction_name, lipid_categories(reaction), (), priority_genes
        )
        if manual_lipid:
            base_audit.update({
                "lipid_manual_gate": "true", "first_failed_gate": "lipid_requires_manual_review",
                "failure_detail": lipid_reason,
            })
            counts["lipid_requires_manual_review"] += 1
            audit_rows.append(base_audit)
            continue

        branches = gpr_to_dnf_branches(reaction.gpr)
        base_audit["boolean_branch_count"] = len(branches)
        leaf_selection: dict[str, dict[str, object]] = {}
        for leaf in sorted({leaf for branch in branches for leaf in branch}):
            candidate_rows = by_reaction_leaf.get((reaction.reaction_id, leaf), [])
            grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
            for item in candidate_rows:
                grouped[item["hx_gene_id"]].append(item)
            evaluated: list[dict[str, object]] = []
            clusters = reaction_clusters.get(reaction.reaction_id, set())
            for gene, rows in sorted(grouped.items()):
                hx_kos = {item["hx_ko_id"] for item in rows if item["hx_ko_id"]}
                statuses = {item["evidence_status"] for item in rows}
                strong_ko = bool(statuses & {"cross_source_supported", "kofam_only"})
                aurli_models_by_leaf: dict[str, set[str]] = defaultdict(set)
                for cluster in clusters:
                    for item in cluster_aurli_rows.get(cluster, []):
                        if item["hx_gene_id"] != gene:
                            continue
                        ortho = orthology.get(item["template_leaf_id"], {})
                        passed, _ = strict_rbh_pass(ortho, thresholds)
                        if passed:
                            aurli_models_by_leaf[item["template_leaf_id"]].add(item["template_model"])
                aurli_leaf_ids = {
                    leaf_id for leaf_id, models in aurli_models_by_leaf.items()
                    if {"iCS1079", "iCY1170_DHA"} <= models
                }
                egg = eggnog.get(gene, {})
                shared_eggnog = split_ids(egg.get("shared_ko_ids", ""))
                swiss_row = swiss.get(gene, {})
                loc = localization.get(gene, {})
                failures = []
                if egg.get("comparison_class") == "disjoint_conflict":
                    failures.append("eggnog_disjoint_conflict")
                if swiss_row.get("evidence_class") == "partial_fragment_or_fusion_candidate":
                    failures.append("swissprot_partial_fragment_or_fusion")
                if int(loc.get("protein_length") or 0) >= 2000 or loc.get("tmbed_chunked") == "true":
                    failures.append("giant_or_chunked_gene_model_risk")
                gene_class = gene_audit.get(gene, {}).get("classification", "")
                if gene_class in {"likely_truncated_gene_model", "likely_false_fusion", "likely_truncated"}:
                    failures.append(f"gene_model_{gene_class}")
                if gene in priority_genes:
                    failures.append("priority_lipid_gene_manual_only")
                local_ok, local_reason = localization_compatible(reaction.compartments, loc)
                if not local_ok:
                    failures.append(local_reason)
                aurli_path = strong_ko and bool(aurli_leaf_ids) and not failures
                multi_path = (
                    strong_ko
                    and egg.get("comparison_class") in {"exact_concordance", "partial_concordance"}
                    and bool(hx_kos & shared_eggnog)
                    and swiss_row.get("evidence_class") == "strong_full_like"
                    and not failures
                )
                evaluated.append({
                    "hx_gene_id": gene, "aurli_rbh_convergence": aurli_path,
                    "ko_eggnog_swiss_convergence": multi_path, "hx_ko_ids": hx_kos,
                    "hx_ko_statuses": statuses, "aurli1_leaf_ids": aurli_leaf_ids,
                    "eggnog": egg, "swiss": swiss_row, "localization_reason": local_reason,
                    "failure_reasons": failures,
                })
            selected, selection_reason = choose_leaf_candidate(evaluated)
            leaf_outcome_counts[selection_reason] += 1
            if selected is not None:
                leaf_selection[leaf] = selected
            for candidate in evaluated or [{
                "hx_gene_id": "", "aurli_rbh_convergence": False, "ko_eggnog_swiss_convergence": False,
                "hx_ko_ids": set(), "hx_ko_statuses": set(), "aurli1_leaf_ids": set(),
                "eggnog": {}, "swiss": {}, "localization_reason": "not_evaluated",
                "failure_reasons": ["no_iVS_leaf_KO_candidate"],
            }]:
                candidate_selected = selected is candidate
                leaf_rows.append({
                    "reaction_id": reaction.reaction_id, "template_leaf_id": leaf,
                    "hx_gene_id": candidate["hx_gene_id"], "candidate_selected": str(candidate_selected).lower(),
                    "selection_path": selection_reason if candidate_selected else "",
                    "hx_ko_ids": ";".join(sorted(candidate["hx_ko_ids"])),
                    "hx_ko_statuses": ";".join(sorted(candidate["hx_ko_statuses"])),
                    "aurli1_leaf_ids": ";".join(sorted(candidate["aurli1_leaf_ids"])),
                    "aurli_rbh_convergence": str(candidate["aurli_rbh_convergence"]).lower(),
                    "eggnog_comparison_class": candidate["eggnog"].get("comparison_class", ""),
                    "eggnog_shared_ko_ids": candidate["eggnog"].get("shared_ko_ids", ""),
                    "swissprot_evidence_class": candidate["swiss"].get("evidence_class", ""),
                    "swissprot_accession": candidate["swiss"].get("swissprot_accession", ""),
                    "reaction_compartments": ";".join(reaction.compartments),
                    "localization_gate": candidate["localization_reason"],
                    "integrity_gate": "PASS" if not candidate["failure_reasons"] else "FAIL",
                    "ambiguity_gate": (
                        selection_reason if selected is None or candidate_selected
                        else f"not_selected;leaf_outcome={selection_reason}"
                    ),
                    "failure_reasons": ";".join(candidate["failure_reasons"]),
                    "evidence_refs": (
                        f"{args.candidate_ledger.relative_to(ROOT)}#{reaction.reaction_id}:{leaf}:{candidate['hx_gene_id']};"
                        f"{args.orthology.relative_to(ROOT)}#{','.join(sorted(candidate['aurli1_leaf_ids']))};"
                        f"{args.eggnog_comparison.relative_to(ROOT)}#{candidate['hx_gene_id']};"
                        f"{args.swissprot.relative_to(ROOT)}#{candidate['hx_gene_id']};"
                        f"{args.localization.relative_to(ROOT)}#{candidate['hx_gene_id']}"
                    ),
                })

        complete_hx_branches = []
        for index, branch in enumerate(branches, 1):
            missing = sorted(branch - set(leaf_selection))
            if missing:
                mapped = []
                action = "unresolved_OR_branch" if len(branches) > 1 else "incomplete_AND_branch"
            else:
                mapped = sorted({str(leaf_selection[leaf]["hx_gene_id"]) for leaf in branch})
                complete_hx_branches.append(mapped)
                action = "complete_branch_retained"
            branch_rows.append({
                "reaction_id": reaction.reaction_id, "template_gpr": reaction.gpr,
                "branch_index": index, "template_branch": " and ".join(sorted(branch)),
                "mapped_hx_branch": " and ".join(mapped), "complete": str(not missing).lower(),
                "missing_or_failed_leaves": ";".join(missing), "branch_action": action,
                "acceptance_state": "accepted_branch" if not missing else "unresolved_branch",
            })
        proposed = render_dnf(complete_hx_branches)
        base_audit["complete_branch_count"] = len(complete_hx_branches)
        base_audit["accepted_hx_gpr"] = proposed
        if not proposed:
            base_audit.update({
                "first_failed_gate": "no_complete_boolean_branch",
                "failure_detail": "Every AND branch has at least one unmapped/failed/ambiguous leaf",
            })
            counts["no_complete_boolean_branch"] += 1
            audit_rows.append(base_audit)
            continue
        decision_id = f"GPR_EXP_{re.sub(r'[^A-Za-z0-9_]', '_', reaction.reaction_id)}"
        unresolved_count = len(branches) - len(complete_hx_branches)
        refs = [
            f"reports/hx308-gpr/expanded-b-supported/leaf_evidence.tsv#{reaction.reaction_id}",
            f"reports/hx308-gpr/expanded-b-supported/boolean_branch_audit.tsv#{reaction.reaction_id}",
        ]
        incremental.append({
            "decision_id": decision_id, "reaction_id": reaction.reaction_id,
            "proposed_gpr": proposed, "acceptance_state": "accepted", "evidence_grade": "B_supported",
            "decision_source": "expanded_iVS_Boolean_AST_T66_KO_plus_independent_convergent_evidence",
            "evidence_refs": ";".join(refs), "curator": "Codex_expanded_evidence_review_pending_owner",
            "notes": (
                f"iVS1191 chemistry/GPR primary template; true DNF accepted {len(complete_hx_branches)}/{len(branches)} complete branches; "
                f"{unresolved_count} original OR branches remain unresolved. Each selected leaf has either unique T66-KO+Aurli RBH convergence "
                "or unique T66-KO+Kofam/eggNOG+full Swiss-Prot convergence. Non-lipid; localization/integrity/ambiguity gates passed."
            ),
        })
        base_audit.update({"acceptance_state": "accepted_expanded_B", "evidence_grade": "B_supported"})
        counts["accepted_incremental"] += 1
        audit_rows.append(base_audit)

    combined = [dict(row) for row in strict_rows] + incremental
    combined.sort(key=lambda row: row["reaction_id"])
    incremental.sort(key=lambda row: row["reaction_id"])
    leaf_rows.sort(key=lambda row: (str(row["reaction_id"]), str(row["template_leaf_id"]), str(row["hx_gene_id"])))
    branch_rows.sort(key=lambda row: (str(row["reaction_id"]), int(row["branch_index"])))
    audit_rows.sort(key=lambda row: str(row["reaction_id"]))
    combined_by_reaction = {row["reaction_id"]: row for row in combined}
    if len(combined_by_reaction) != len(combined):
        raise ValueError("Expanded decisions contain duplicate reaction IDs")
    if any(combined_by_reaction[row["reaction_id"]] != row for row in strict_rows):
        raise ValueError("Strict decision row changed while constructing expanded layer")
    selected_leaf_rows = [row for row in leaf_rows if row["candidate_selected"] == "true"]
    if any(row["failure_reasons"] or row["integrity_gate"] != "PASS" for row in selected_leaf_rows):
        raise ValueError("A selected expanded leaf retains a failed risk gate")
    complete_by_reaction: dict[str, list[frozenset[str]]] = defaultdict(list)
    for row in branch_rows:
        if row["complete"] == "true":
            complete_by_reaction[str(row["reaction_id"])].append(
                frozenset(str(row["mapped_hx_branch"]).split(" and "))
            )
    for row in incremental:
        if set(gpr_to_dnf_branches(row["proposed_gpr"])) != set(complete_by_reaction[row["reaction_id"]]):
            raise ValueError(f"Boolean branch provenance mismatch for {row['reaction_id']}")
    if any(
        row["lipid_manual_gate"] == "true" and str(row["acceptance_state"]).startswith("accepted")
        for row in audit_rows
    ):
        raise ValueError("A manual lipid reaction entered the expanded accepted layer")
    write_tsv(args.output, DECISION_FIELDS, combined)
    write_tsv(args.report_dir / "incremental_decisions.tsv", DECISION_FIELDS, incremental)
    write_tsv(args.report_dir / "leaf_evidence.tsv", LEAF_FIELDS, leaf_rows)
    write_tsv(args.report_dir / "boolean_branch_audit.tsv", BRANCH_FIELDS, branch_rows)
    write_tsv(args.report_dir / "reaction_gate_audit.tsv", AUDIT_FIELDS, audit_rows)

    accepted_genes = sorted({gene for row in combined for gene in re.findall(r"A\d+", row["proposed_gpr"])})
    build_validation: dict[str, object] = {"status": "not_built_or_not_validated"}
    card_path = args.built_model_dir / "model_card.json"
    provenance_path = args.built_model_dir / "build_provenance.json"
    qa_path = args.built_model_dir / "sbml_roundtrip.json"
    independent_qa_path = args.report_dir / "independent_sbml_roundtrip.json"
    if card_path.exists() and provenance_path.exists() and qa_path.exists():
        card = json.loads(card_path.read_text(encoding="utf-8"))
        provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
        qa = json.loads(qa_path.read_text(encoding="utf-8"))
        independent_qa = json.loads(independent_qa_path.read_text(encoding="utf-8")) if independent_qa_path.exists() else {}
        recorded = provenance.get("inputs", {}).get("accepted_decisions", "")
        current = sha256(args.output)
        build_validation = {
            "status": "PASS_current_inputs" if (
                card.get("structural_qa") == "PASS" and qa.get("status") == "PASS"
                and independent_qa.get("status") == "PASS" and recorded == current
                and independent_qa.get("model_sha256") == card.get("model_sha256")
            ) else "STALE_OR_FAILED",
            "model_id": card.get("model_id"), "model_sha256": card.get("model_sha256"),
            "accepted_gpr_reactions": card.get("accepted_gpr_reaction_count"),
            "accepted_model_genes": card.get("frozen_gene_set", {}).get("accepted_model_gene_count"),
            "structural_qa": card.get("structural_qa"),
            "decision_hash_current": current, "decision_hash_at_build": recorded,
            "independent_roundtrip": independent_qa.get("status"),
        }
    leaf_failure_counts: Counter[str] = Counter()
    for row in leaf_rows:
        leaf_failure_counts.update(item for item in str(row["failure_reasons"]).split(";") if item)
    selection_path_counts = Counter(str(row["selection_path"]) for row in selected_leaf_rows)
    unresolved_or_branches = sum(
        row["branch_action"] == "unresolved_OR_branch" for row in branch_rows
    )
    summary = {
        "scope": "expanded B-supported HX-308 GPR decisions on the unchanged iVS1191 chemistry scaffold",
        "strict_reactions_carried_forward": len(strict_rows),
        "expanded_incremental_reactions": len(incremental),
        "expanded_total_reactions": len(combined),
        "expanded_unique_hx_genes": len(accepted_genes),
        "accepted_lipid_reactions": 0,
        "gate_counts": dict(sorted(counts.items())),
        "selected_leaf_count": len(selected_leaf_rows),
        "selected_leaf_path_counts": dict(sorted(selection_path_counts.items())),
        "leaf_selection_outcome_counts": dict(sorted(leaf_outcome_counts.items())),
        "leaf_failure_reason_counts": dict(sorted(leaf_failure_counts.items())),
        "unresolved_original_OR_branches": unresolved_or_branches,
        "boolean_policy": "true AST to DNF; AND branch requires every leaf; complete original OR branches retained; incomplete OR branches remain unresolved; no inferred paralog OR",
        "evidence_policy": "selected leaf requires T66 KO plus either unique Aurli RBH convergence through both iCS1079 and iCY1170_DHA or unique KOfam/eggNOG/full-SwissProt convergence",
        "localization_policy": "cytosol rejects SP/multipass/strong WoLF conflict; non-cytosolic contexts require positive compartment evidence; unsupported contexts remain manual",
        "risk_policy": "eggNOG disjoint, SwissProt partial/fusion, giant/chunked proteins, near-best ambiguity, known gene-model risks and all lipid classes are downgraded",
        "interpro_policy": "future full InterPro can corroborate or trigger conflicts; it cannot independently add an accepted gene/reaction",
        "build_validation": build_validation,
        "input_hashes": {
            "iVS1191": sha256(args.ivs), "strict_decisions": sha256(args.strict),
            "candidate_ledger": sha256(args.candidate_ledger), "orthology": sha256(args.orthology),
            "eggnog_comparison": sha256(args.eggnog_comparison), "swissprot": sha256(args.swissprot),
            "localization": sha256(args.localization), "gene_audit": sha256(args.gene_audit),
        },
        "outputs": {
            "expanded_builder_input": str(args.output.relative_to(ROOT)),
            "incremental_decisions": str((args.report_dir / "incremental_decisions.tsv").relative_to(ROOT)),
            "leaf_evidence": str((args.report_dir / "leaf_evidence.tsv").relative_to(ROOT)),
            "boolean_branch_audit": str((args.report_dir / "boolean_branch_audit.tsv").relative_to(ROOT)),
            "reaction_gate_audit": str((args.report_dir / "reaction_gate_audit.tsv").relative_to(ROOT)),
        },
    }
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.report_dir / "README.md").write_text(
        "# Expanded B-supported HX-308 GPR layer\n\n"
        f"The strict layer remains unchanged at **{len(strict_rows)} reactions**. The expanded layer adds "
        f"**{len(incremental)} reactions**, for **{len(combined)} accepted reaction GPRs** and "
        f"**{len(accepted_genes)} unique HX-308 genes**. No lipid reaction was automatically accepted.\n\n"
        "## Interpretation\n\n"
        "iVS1191 is the primary reaction chemistry and Boolean template. Each T66 leaf is evaluated independently. "
        "A selected HX gene requires the T66-leaf KO path plus either a unique high-coverage Aurli1 RBH converging "
        "through both the iCS1079 and iCY1170_DHA members of the same reaction cluster, or a unique "
        "KOfam/eggNOG/full-Swiss-Prot convergence. "
        "Shared KO paralogs are never all converted into an inferred OR.\n\n"
        "Rules are parsed as a Boolean AST and expanded to true DNF. Every AND leaf must pass. For original OR or "
        "mixed rules, complete branches are retained and missing branches remain explicitly unresolved in "
        "`boolean_branch_audit.tsv`. This preserves supported isoenzymes without pretending that an incomplete "
        "complex is functional.\n\n"
        "Non-cytosolic reactions require positive localization/topology evidence. eggNOG disjoint conflicts, "
        "Swiss-Prot partial/fusion evidence, giant/chunked proteins, known gene-model risks and ambiguous candidate "
        "sets are downgraded. PUFA/FAS/ELO/DES/TAG/phospholipid/lipolysis/beta-oxidation remain manual. Future "
        "InterPro results can corroborate or trigger a conflict, but cannot independently expand acceptance.\n\n"
        "## Draft build\n\n"
        f"`iHX308_GEM_v0_1_expanded_B_draft` build validation: **{build_validation.get('status')}**. "
        f"Model SHA-256: `{build_validation.get('model_sha256', '')}`. It contains the unchanged iVS1191 chemistry "
        "scaffold with all T66 GPRs removed before the expanded HX rules were installed. Biomass remains the "
        "explicit provisional iVS-derived, non-HX-measured draft objective; nutrient uptake remains closed by default.\n\n"
        "## Outputs\n\n"
        "- `config/hx308_stage1_expanded_gpr_decisions.tsv`: strict carry-forward plus expanded decisions;\n"
        "- `incremental_decisions.tsv`: expanded additions only;\n"
        "- `leaf_evidence.tsv`: every evaluated leaf/candidate and failed gates;\n"
        "- `boolean_branch_audit.tsv`: complete and unresolved DNF branches;\n"
        "- `reaction_gate_audit.tsv`: one row per iVS1191 reaction;\n"
        "- `summary.json`: frozen policies, counts, input hashes and build validation;\n"
        "- `independent_sbml_roundtrip.json`: independent structural QA.\n\n"
        "`accepted` is eligibility for this expanded research draft, not release acceptance. Owner decision, "
        "independent review, MEMOTE failures and HX-specific metabolic tasks remain separate gates.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
