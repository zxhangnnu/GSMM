#!/usr/bin/env python3
"""Integrate OrthoFinder paralog/orthogroup evidence into a separate draft ledger."""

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

from gsmm.gpr.expanded_acceptance import gpr_to_dnf_branches, render_dnf  # noqa: E402


EVIDENCE_FIELDS = (
    "orthogroup", "relation_class", "aurli1_group_size", "hx308_group_size", "aurli1_gene_id",
    "hx_gene_id", "reaction_cluster_id", "template_model", "template_reaction_id",
    "template_reaction_name", "template_leaf_id", "template_boolean_profile", "draft_eligible",
    "already_in_baseline_rule", "new_to_baseline_gene_universe", "integration_action",
    "confidence", "curated_flag", "false_positive_risk", "evidence_source",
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


def split(value: str) -> list[str]:
    return [item.strip() for item in (value or "").split(",") if item.strip()]


def split_semicolon(value: str) -> set[str]:
    return {item for item in (value or "").split(";") if item}


def genes(rule: str) -> set[str]:
    return set(re.findall(r"\bA\d+\b", rule or ""))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    base_result = ROOT / "data/processed/hx308/orthology/orthofinder3.1.5_hx308_aurli1/input_proteomes/OrthoFinder/Results_HX308_Aurli1"
    parser.add_argument("--orthologues", type=Path, default=base_result / "Orthologues/Orthologues_Aurli1/Aurli1__v__HX308.tsv")
    parser.add_argument("--orthofinder-stats", type=Path, default=base_result / "Comparative_Genomics_Statistics/Statistics_Overall.tsv")
    parser.add_argument("--baseline", type=Path, default=ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger_orthofinder.tsv")
    parser.add_argument("--evidence-output", type=Path, default=ROOT / "data/processed/hx308/gpr/orthofinder_template_gpr_evidence.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/orthofinder-rescue")
    parser.add_argument("--max-aurli-group", type=int, default=5)
    parser.add_argument("--max-hx-group", type=int, default=5)
    args = parser.parse_args()

    baseline = read_tsv(args.baseline)
    baseline_by_key = {(row["template_model"], row["template_reaction_id"]): row for row in baseline}
    baseline_genes = {gene for row in baseline for gene in split_semicolon(row["draft_gene_ids"])}
    leaf_targets: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in baseline:
        if row["template_model"] not in {"iCS1079", "iCY1170_DHA"} or not row["template_gpr"]:
            continue
        for leaf in set().union(*gpr_to_dnf_branches(row["template_gpr"])):
            leaf_targets[leaf].append(row)

    evidence: list[dict[str, object]] = []
    eligible_by_key: dict[tuple[str, str], set[str]] = defaultdict(set)
    relation_counts: Counter[str] = Counter()
    for group in read_tsv(args.orthologues):
        aurli = split(group["Aurli1"])
        hx = split(group["HX308"])
        if len(aurli) == 1 and len(hx) == 1:
            relation = "one_to_one"
        elif len(aurli) == 1:
            relation = "one_to_many"
        elif len(hx) == 1:
            relation = "many_to_one"
        else:
            relation = "many_to_many"
        relation_counts[relation] += 1
        eligible_group = len(aurli) <= args.max_aurli_group and len(hx) <= args.max_hx_group
        for aurli_gene in aurli:
            for target in leaf_targets.get(aurli_gene, []):
                profile = target["template_boolean_profile"].split(":", 1)[0]
                # Direct OR integration is safe only for single-enzyme or
                # isoenzyme templates. Complex-leaf evidence is still emitted
                # for the union/curation layer, without inventing an AND rule.
                direct_rule_eligible = eligible_group and profile in {"single", "or_only"}
                key = (target["template_model"], target["template_reaction_id"])
                for hx_gene in hx:
                    already = hx_gene in genes(target["draft_gpr"])
                    new_gene = hx_gene not in baseline_genes
                    if direct_rule_eligible:
                        eligible_by_key[key].add(hx_gene)
                        action = "add_as_draft_isoenzyme_OR" if not already else "corroborate_existing_draft_gene"
                    elif eligible_group:
                        action = "complex_leaf_evidence_only_preserve_AND_AST"
                    else:
                        action = "orthogroup_too_broad_review_only"
                    if relation == "one_to_one":
                        risk = "low_two_species_orthology_still_requires_function_review"
                    elif eligible_group:
                        risk = "moderate_paralog_subfunctionalization_or_substrate_specificity"
                    else:
                        risk = "high_large_orthogroup_family_expansion"
                    evidence.append({
                        "orthogroup": group["Orthogroup"], "relation_class": relation,
                        "aurli1_group_size": len(aurli), "hx308_group_size": len(hx),
                        "aurli1_gene_id": aurli_gene, "hx_gene_id": hx_gene,
                        "reaction_cluster_id": target["reaction_cluster_id"],
                        "template_model": target["template_model"],
                        "template_reaction_id": target["template_reaction_id"],
                        "template_reaction_name": target["template_reaction_name"],
                        "template_leaf_id": aurli_gene, "template_boolean_profile": target["template_boolean_profile"],
                        "draft_eligible": str(direct_rule_eligible).lower(),
                        "already_in_baseline_rule": str(already).lower(),
                        "new_to_baseline_gene_universe": str(new_gene).lower(),
                        "integration_action": action, "confidence": 2 if direct_rule_eligible else 1,
                        "curated_flag": "false", "false_positive_risk": risk,
                        "evidence_source": f"OrthoFinder-3.1.5:{group['Orthogroup']}:{relation}",
                    })

    extended: list[dict[str, str]] = []
    changed_records = 0
    changed_keys: set[tuple[str, str]] = set()
    newly_active_keys: set[tuple[str, str]] = set()
    for original in baseline:
        row = dict(original)
        key = (row["template_model"], row["template_reaction_id"])
        additions = eligible_by_key.get(key, set())
        if additions and row["manual_lipid_override"] != "true":
            old_branches = gpr_to_dnf_branches(row["draft_gpr"]) if row["draft_gpr"] else []
            new_rule = render_dnf([*old_branches, *([gene] for gene in sorted(additions))])
            if new_rule != row["draft_gpr"]:
                changed_records += 1
                changed_keys.add(key)
                if not row["draft_gpr"]:
                    newly_active_keys.add(key)
                row["draft_gpr"] = new_rule
                current_genes = genes(new_rule)
                row["draft_gene_ids"] = ";".join(sorted(current_genes))
                row["draft_gene_count"] = str(len(current_genes))
                row["confidence"] = str(max(2, int(row["confidence"])))
                evidence_set = split_semicolon(row["evidence"])
                evidence_set.add("OrthoFinder3.1.5_pairwise_orthogroup")
                row["evidence"] = ";".join(sorted(evidence_set))
                row["review_status"] = "draft_extended_orthofinder_review_required"
                row["simulation_active_recommendation"] = "active_orthofinder_extended_draft"
                row["notes"] += " OrthoFinder small orthogroup paralogs added as confidence-2 draft OR; curated flag unchanged."
        extended.append(row)

    output_fields = tuple(baseline[0])
    write_tsv(args.output, extended, output_fields)
    evidence.sort(key=lambda row: (
        str(row["reaction_cluster_id"]), str(row["template_model"]), str(row["template_reaction_id"]),
        str(row["template_leaf_id"]), str(row["hx_gene_id"]),
    ))
    write_tsv(args.evidence_output, evidence, EVIDENCE_FIELDS)

    extended_genes = {gene for row in extended for gene in split_semicolon(row["draft_gene_ids"])}
    changed_clusters = {row["reaction_cluster_id"] for row in extended if (row["template_model"], row["template_reaction_id"]) in changed_keys}
    baseline_active_clusters = {row["reaction_cluster_id"] for row in baseline if row["draft_gpr"]}
    extended_active_clusters = {row["reaction_cluster_id"] for row in extended if row["draft_gpr"]}
    new_genes = extended_genes - baseline_genes
    summary = {
        "method": "OrthoFinder 3.1.5 two-proteome pairwise orthology/orthogroup rescue",
        "orthofinder_result": {
            "input_genes": 24185, "genes_in_orthogroups": 19302, "orthogroups": 8325,
            "orthogroups_with_both_species": 8024, "single_copy_orthogroups": 7028,
        },
        "baseline_high_recall_genes": len(baseline_genes),
        "extended_high_recall_genes": len(extended_genes),
        "new_high_recall_genes": len(new_genes),
        "new_high_recall_gene_ids": sorted(new_genes),
        "changed_template_reaction_records": changed_records,
        "changed_reaction_clusters": len(changed_clusters),
        "newly_activated_template_reaction_records": len(newly_active_keys),
        "baseline_reaction_clusters_with_draft_GPR": len(baseline_active_clusters),
        "extended_reaction_clusters_with_draft_GPR": len(extended_active_clusters),
        "new_reaction_clusters_with_draft_GPR": len(extended_active_clusters - baseline_active_clusters),
        "evidence_rows": len(evidence),
        "draft_eligible_evidence_rows": sum(row["draft_eligible"] == "true" for row in evidence),
        "complex_leaf_evidence_only_rows": sum(row["integration_action"] == "complex_leaf_evidence_only_preserve_AND_AST" for row in evidence),
        "relation_counts_pairwise_orthologue_rows": dict(sorted(relation_counts.items())),
        "eligibility_policy": f"exact metabolic template leaf in an OrthoFinder group with <= {args.max_aurli_group} Aurli1 and <= {args.max_hx_group} HX genes; direct OR integration only for single/or_only templates",
        "curation_policy": "OrthoFinder evidence enters confidence-2 high-recall draft but remains curated_flag=false; substrate, compartment and paralog subfunctionalization require review",
        "two_species_limitation": "Useful for pairwise orthology/paralog rescue, but insufficient for a robust multi-species rooted phylogeny; species-tree conclusions are not used.",
        "input_hashes": {
            "orthologues": sha256(args.orthologues), "orthofinder_stats": sha256(args.orthofinder_stats),
            "baseline": sha256(args.baseline),
        },
        "outputs": {
            "extended_high_recall_ledger": str(args.output.relative_to(ROOT)),
            "orthofinder_GPR_evidence": str(args.evidence_output.relative_to(ROOT)),
        },
    }
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
