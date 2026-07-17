"""Parse all-protein DIAMOND searches against reviewed UniProtKB/Swiss-Prot."""

from __future__ import annotations

import csv
import re
from pathlib import Path


FIELDS = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovhsp", "scovhsp", "stitle",
)
ACCESSION = re.compile(r"^(?:sp\|)?([^|]+)(?:\|.*)?$")


def read_hits(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", fieldnames=FIELDS))


def evidence_class(hit: dict[str, str]) -> str:
    identity = float(hit["pident"])
    alignment = int(hit["length"])
    qcov = float(hit["qcovhsp"])
    scov = float(hit["scovhsp"])
    if identity >= 35 and alignment >= 100 and qcov >= 70 and scov >= 70:
        return "strong_full_like"
    if identity >= 25 and alignment >= 100 and qcov >= 70 and scov >= 70:
        return "remote_full_length_candidate"
    if identity >= 30 and alignment >= 100:
        return "partial_fragment_or_fusion_candidate"
    return "weak_or_ambiguous"


def best_hits(hits: list[dict[str, str]]) -> list[dict[str, str]]:
    chosen: dict[str, dict[str, str]] = {}
    for hit in hits:
        current = chosen.get(hit["qseqid"])
        if current is None or float(hit["bitscore"]) > float(current["bitscore"]):
            chosen[hit["qseqid"]] = hit
    rows = []
    for gene_id, hit in sorted(chosen.items()):
        accession_match = ACCESSION.match(hit["sseqid"])
        rows.append({
            "gene_id": gene_id,
            "swissprot_accession": accession_match.group(1) if accession_match else hit["sseqid"],
            "swissprot_sequence_id": hit["sseqid"],
            "swissprot_title": hit["stitle"],
            "pident": hit["pident"],
            "alignment_length": hit["length"],
            "query_length": hit["qlen"],
            "reference_length": hit["slen"],
            "query_coverage_pct": hit["qcovhsp"],
            "reference_coverage_pct": hit["scovhsp"],
            "evalue": hit["evalue"],
            "bitscore": hit["bitscore"],
            "evidence_class": evidence_class(hit),
        })
    return rows


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        if not rows:
            return
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
