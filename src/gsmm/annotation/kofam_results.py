"""Parse adaptive-threshold KofamScan results and compare supplier KO evidence."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path


def read_supplier_kos(path: Path) -> dict[str, set[str]]:
    result: defaultdict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or [])
        if {"gene_id", "ko_id"}.issubset(fields):
            for row in reader:
                if row["ko_id"]:
                    result[row["gene_id"]].add(row["ko_id"])
        elif {"gene_id", "ko_ids"}.issubset(fields):
            for row in reader:
                result[row["gene_id"]].update(item for item in row["ko_ids"].split(";") if item)
        else:
            raise ValueError("Supplier evidence table lacks gene_id plus ko_id/ko_ids")
    return dict(result)


def read_accepted_kofam_hits(path: Path) -> list[dict[str, str]]:
    hits = []
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            if raw_line.startswith("#") or not raw_line.strip():
                continue
            fields = raw_line.rstrip("\r\n").split("\t", 6)
            if len(fields) != 7:
                raise ValueError(f"Expected seven Kofam detail-tsv fields at {path}:{line_number}")
            marker, gene_id, ko_id, threshold, score, e_value, definition = fields
            if marker.strip() != "*":
                continue
            hits.append({
                "gene_id": gene_id.strip(),
                "ko_id": ko_id.strip(),
                "threshold": threshold.strip(),
                "score": score.strip(),
                "e_value": e_value.strip(),
                "ko_definition": definition.strip().strip('"').replace('""', '"'),
            })
    return hits


def compare_hits(
    hits: list[dict[str, str]],
    supplier_kos: dict[str, set[str]],
    excluded_gene_ids: set[str],
) -> list[dict[str, str]]:
    rows = []
    for hit in hits:
        supplier = supplier_kos.get(hit["gene_id"], set())
        if hit["gene_id"] in excluded_gene_ids:
            comparison = "excluded_from_gpr"
        elif hit["ko_id"] in supplier:
            comparison = "concordant"
        elif supplier:
            comparison = "additional_or_conflicting_ko"
        else:
            comparison = "new_ko_for_gene"
        threshold = float(hit["threshold"])
        score = float(hit["score"])
        rows.append({
            **hit,
            "score_to_threshold": f"{score / threshold:.6f}" if threshold else "",
            "supplier_ko_ids": ";".join(sorted(supplier)),
            "comparison": comparison,
            "excluded_from_metabolic_gpr": str(hit["gene_id"] in excluded_gene_ids).lower(),
        })
    return rows


def summarize(rows: list[dict[str, str]], supplier_kos: dict[str, set[str]]) -> dict[str, object]:
    by_gene: defaultdict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_gene[row["gene_id"]].append(row)
    supplier_genes = {gene for gene, kos in supplier_kos.items() if kos}
    accepted_genes = set(by_gene)
    concordant_genes = {
        gene for gene, hits in by_gene.items() if any(hit["comparison"] == "concordant" for hit in hits)
    }
    conflict_genes = {
        gene for gene, hits in by_gene.items()
        if any(hit["comparison"] == "additional_or_conflicting_ko" for hit in hits)
    }
    new_genes = accepted_genes - supplier_genes
    return {
        "adaptive_threshold_accepted_gene_ko_pairs": len(rows),
        "genes_with_accepted_kofam_ko": len(accepted_genes),
        "unique_accepted_kos": len({row["ko_id"] for row in rows}),
        "genes_newly_assigned_a_ko": len(new_genes),
        "genes_with_supplier_concordance": len(concordant_genes),
        "genes_with_additional_or_conflicting_ko": len(conflict_genes),
        "supplier_ko_genes_without_accepted_kofam_hit": len(supplier_genes - accepted_genes),
        "excluded_gene_hits": sum(row["excluded_from_metabolic_gpr"] == "true" for row in rows),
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
