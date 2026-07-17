"""Consolidate supplier and KOfam gene–KO evidence without hiding conflicts."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path


def read_supplier_pairs(path: Path) -> tuple[dict[tuple[str, str], dict[str, str]], set[str]]:
    pairs = {}
    excluded = set()
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            pairs[(row["gene_id"], row["ko_id"])] = row
            if row["excluded_from_metabolic_gpr"] == "true":
                excluded.add(row["gene_id"])
    return pairs, excluded


def read_kofam_pairs(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {(row["gene_id"], row["ko_id"]): row for row in reader}


def merge_evidence(
    supplier: dict[tuple[str, str], dict[str, str]],
    kofam: dict[tuple[str, str], dict[str, str]],
    excluded_gene_ids: set[str],
) -> list[dict[str, str]]:
    supplier_by_gene: defaultdict[str, set[str]] = defaultdict(set)
    kofam_by_gene: defaultdict[str, set[str]] = defaultdict(set)
    for gene_id, ko_id in supplier:
        supplier_by_gene[gene_id].add(ko_id)
    for gene_id, ko_id in kofam:
        kofam_by_gene[gene_id].add(ko_id)

    rows = []
    for gene_id, ko_id in sorted(set(supplier) | set(kofam)):
        supplier_row = supplier.get((gene_id, ko_id), {})
        kofam_row = kofam.get((gene_id, ko_id), {})
        sources = [item for item in supplier_row.get("sources", "").split(";") if item]
        if kofam_row:
            sources.append("KofamScan-1.3.0/KOfam-2026-06-01")
        if supplier_row and kofam_row:
            status = "cross_source_supported"
        elif kofam_row:
            status = "kofam_only"
        else:
            status = "supplier_only_unconfirmed_by_kofam"
        supplier_set = supplier_by_gene.get(gene_id, set())
        kofam_set = kofam_by_gene.get(gene_id, set())
        gene_level_conflict = bool(supplier_set and kofam_set and supplier_set != kofam_set)
        rows.append({
            "gene_id": gene_id,
            "ko_id": ko_id,
            "sources": ";".join(sources),
            "evidence_status": status,
            "supplier_gene_relationship": supplier_row.get("gene_level_relationship", ""),
            "gene_level_supplier_vs_kofam_conflict": str(gene_level_conflict).lower(),
            "kofam_threshold": kofam_row.get("threshold", ""),
            "kofam_score": kofam_row.get("score", ""),
            "kofam_score_to_threshold": kofam_row.get("score_to_threshold", ""),
            "kofam_e_value": kofam_row.get("e_value", ""),
            "excluded_from_metabolic_gpr": str(gene_id in excluded_gene_ids).lower(),
        })
    return rows


def summarize(rows: list[dict[str, str]]) -> dict[str, object]:
    genes = {row["gene_id"] for row in rows}
    status_counts: defaultdict[str, int] = defaultdict(int)
    for row in rows:
        status_counts[row["evidence_status"]] += 1
    return {
        "gene_ko_pairs": len(rows),
        "genes_with_any_ko": len(genes),
        "unique_ko_ids": len({row["ko_id"] for row in rows}),
        "pair_evidence_status": dict(sorted(status_counts.items())),
        "genes_with_supplier_kofam_set_difference": len({
            row["gene_id"] for row in rows
            if row["gene_level_supplier_vs_kofam_conflict"] == "true"
        }),
        "excluded_gene_ids": sorted({
            row["gene_id"] for row in rows if row["excluded_from_metabolic_gpr"] == "true"
        }),
    }


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_summary(summary: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
