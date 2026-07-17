"""Parse targeted thraustochytrid lipid-gene homology evidence."""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path


DIAMOND_FIELDS = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovhsp", "scovhsp",
)


def normalized_gene_family(gene_name: str) -> str:
    value = gene_name.strip().replace("D8DES", "Δ8DES").replace("D6DES", "Δ6DES")
    value = re.sub(r"^[A-Za-z]+_", "", value)
    value = re.sub(r"\s*\(partial\)\s*", "", value, flags=re.IGNORECASE)
    value = re.sub(r"-\d+$", "", value)
    return value


def read_reference_metadata(path: Path) -> dict[str, dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["reference_id"]: row for row in reader}


def read_diamond_hits(path: Path) -> list[dict[str, str]]:
    rows = []
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", fieldnames=DIAMOND_FIELDS)
        for row in reader:
            if row["qseqid"]:
                rows.append(row)
    return rows


def classify_hit(hit: dict[str, str]) -> str:
    identity = float(hit["pident"])
    alignment = int(hit["length"])
    qcov = float(hit["qcovhsp"])
    scov = float(hit["scovhsp"])
    if identity >= 35 and alignment >= 150 and qcov >= 50 and scov >= 70:
        return "strong_full_like"
    if identity >= 30 and alignment >= 100 and (qcov < 50 or scov < 70):
        return "partial_fragment_or_fusion_candidate"
    return "weak_or_ambiguous"


def best_hits_by_family(
    hits: list[dict[str, str]], metadata: dict[str, dict[str, str]],
) -> list[dict[str, str]]:
    grouped: defaultdict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for hit in hits:
        meta = metadata[hit["sseqid"]]
        family = normalized_gene_family(meta["gene_name"])
        grouped[(hit["qseqid"], family)].append(hit)

    rows = []
    for (query, family), candidates in grouped.items():
        hit = max(candidates, key=lambda item: float(item["bitscore"]))
        meta = metadata[hit["sseqid"]]
        rows.append({
            "gene_id": query,
            "reference_family": family,
            "reference_gene_name": meta["gene_name"],
            "reference_species_type": meta["species_type"],
            "reference_accession": meta["accession"],
            "pident": hit["pident"],
            "alignment_length": hit["length"],
            "query_length": hit["qlen"],
            "reference_length": hit["slen"],
            "query_coverage_pct": hit["qcovhsp"],
            "reference_coverage_pct": hit["scovhsp"],
            "evalue": hit["evalue"],
            "bitscore": hit["bitscore"],
            "evidence_class": classify_hit(hit),
            "review_note": (
                "homology candidate only; confirm domains/localization and resolve paralogs before GPR"
            ),
        })
    return sorted(rows, key=lambda row: (row["gene_id"], -float(row["bitscore"])))


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
