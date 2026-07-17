#!/usr/bin/env python3
"""Summarize whole-proteome eggNOG results and extract lipid/PUFA candidates."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.orthology import (  # noqa: E402
    build_priority_evidence_rows,
    compare_ko_assignments,
    read_emapper_annotations,
    read_fasta_lengths,
    extract_ko_assignments,
    sha256_file,
    summarize_emapper,
    write_json,
    write_tsv,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--annotations", type=Path, required=True)
    parser.add_argument("--run-manifest", type=Path, required=True)
    parser.add_argument("--ko-consensus", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--lipid-candidates", type=Path, required=True)
    parser.add_argument("--ko-comparison", type=Path, required=True)
    parser.add_argument("--lipid-priority-config", type=Path, required=True)
    parser.add_argument("--lipid-priority-evidence", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.run_manifest.read_text(encoding="utf-8"))
    if not manifest.get("annotation_completed"):
        raise RuntimeError("eggNOG run manifest does not certify a completed annotation action")
    protein_lengths = read_fasta_lengths(args.proteins)
    if manifest.get("protein_query_count") != len(protein_lengths):
        raise RuntimeError("eggNOG run manifest query count does not match FASTA")
    if manifest.get("protein_sha256") != sha256_file(args.proteins):
        raise RuntimeError("eggNOG run manifest input hash does not match FASTA")
    rows = read_emapper_annotations(args.annotations)
    summary, lipid_rows = summarize_emapper(protein_lengths, rows)
    eggnog_kos = extract_ko_assignments(rows)
    consensus_kos: dict[str, set[str]] = {}
    excluded = set()
    with args.ko_consensus.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            consensus_kos.setdefault(row["gene_id"], set()).add(row["ko_id"])
            if row["excluded_from_metabolic_gpr"] == "true":
                excluded.add(row["gene_id"])
    shared = set(eggnog_kos) & set(consensus_kos)
    summary.update({
        "consensus_ko_genes_before_eggnog": len(consensus_kos),
        "genes_newly_given_a_ko_by_eggnog": len(set(eggnog_kos) - set(consensus_kos)),
        "shared_genes_with_any_concordant_ko": sum(
            bool(eggnog_kos[gene] & consensus_kos[gene]) for gene in shared
        ),
        "shared_genes_with_disjoint_ko_sets": sum(
            not bool(eggnog_kos[gene] & consensus_kos[gene]) for gene in shared
        ),
        "new_gene_ko_pairs_from_eggnog": sum(
            ko not in consensus_kos.get(gene, set())
            for gene, kos in eggnog_kos.items() for ko in kos
        ),
        "excluded_gene_ids_with_eggnog_ko": sorted(excluded & set(eggnog_kos)),
    })
    summary["input_sha256"] = sha256_file(args.proteins)
    summary["annotations_sha256"] = sha256_file(args.annotations)
    with args.lipid_priority_config.open(encoding="utf-8", newline="") as handle:
        priority_rows = list(csv.DictReader(handle, delimiter="\t"))
    priority_evidence = build_priority_evidence_rows(protein_lengths, rows, priority_rows)
    summary["curated_lipid_priority_genes"] = len(priority_evidence)
    summary["curated_lipid_priority_genes_with_eggnog_record"] = sum(
        row["eggnog_record_status"] == "annotated" for row in priority_evidence
    )
    summary["curated_lipid_priority_genes_with_eggnog_ko"] = sum(
        bool(row["eggnog_ko_ids"]) for row in priority_evidence
    )
    write_json(summary, args.summary)
    write_tsv(lipid_rows, args.lipid_candidates)
    write_tsv(compare_ko_assignments(eggnog_kos, consensus_kos), args.ko_comparison)
    write_tsv(priority_evidence, args.lipid_priority_evidence)


if __name__ == "__main__":
    main()
