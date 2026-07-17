#!/usr/bin/env python3
"""Summarize reviewed-protein homology coverage and flag partial/fused models."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--raw-hits", type=Path, required=True)
    parser.add_argument("--supplier-evidence", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--partial-review", type=Path, required=True)
    args = parser.parse_args()
    with args.input.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with args.raw_hits.open(encoding="utf-8") as handle:
        raw_count = sum(bool(line.strip()) for line in handle)
    with args.supplier_evidence.open(encoding="utf-8", newline="") as handle:
        supplier_rows = list(csv.DictReader(handle, delimiter="\t"))
    supplier_accessions = {
        row["gene_id"]: row["swissprot_accession"]
        for row in supplier_rows if row["swissprot_accession"]
    }
    new_by_gene = {row["gene_id"]: row for row in rows}
    newly_hit = set(new_by_gene) - set(supplier_accessions)
    shared = set(new_by_gene) & set(supplier_accessions)
    classes = Counter(row["evidence_class"] for row in rows)
    partial = [row for row in rows if row["evidence_class"] == "partial_fragment_or_fusion_candidate"]
    partial.sort(key=lambda row: (-float(row["pident"]), float(row["query_coverage_pct"])))
    args.partial_review.parent.mkdir(parents=True, exist_ok=True)
    with args.partial_review.open("w", encoding="utf-8", newline="") as handle:
        if partial:
            writer = csv.DictWriter(handle, fieldnames=list(partial[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(partial)
    summary = {
        "database": "UniProtKB/Swiss-Prot 2026_02",
        "database_entries": 575503,
        "search_software": "DIAMOND 2.2.4",
        "submitted_queries": 9326,
        "raw_pairwise_alignments": raw_count,
        "queries_with_a_swissprot_hit": len(rows),
        "queries_without_a_swissprot_hit": 9326 - len(rows),
        "best_hit_evidence_class_counts": dict(classes),
        "supplier_genes_with_swissprot_accession": len(supplier_accessions),
        "genes_newly_given_a_current_swissprot_hit": len(newly_hit),
        "newly_hit_genes_with_strong_or_remote_full_length_evidence": sum(
            new_by_gene[gene]["evidence_class"]
            in {"strong_full_like", "remote_full_length_candidate"}
            for gene in newly_hit
        ),
        "shared_genes_with_same_top_accession": sum(
            new_by_gene[gene]["swissprot_accession"] == supplier_accessions[gene]
            for gene in shared
        ),
        "shared_genes_with_different_current_top_accession": sum(
            new_by_gene[gene]["swissprot_accession"] != supplier_accessions[gene]
            for gene in shared
        ),
        "annotation_guardrail": (
            "Reviewed-protein homology is independent evidence, not an automatic GPR; "
            "partial/fusion candidates require gene-model and domain review."
        ),
    }
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.summary.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
