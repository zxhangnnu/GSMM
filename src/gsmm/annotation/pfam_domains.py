"""Parse Pfam/HMMER domain results for auditable protein architectures."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


PFAM_FIELDS = (
    "gene_id", "pfam_name", "pfam_accession", "pfam_length", "protein_length",
    "full_evalue", "full_score", "domain_index", "domain_count", "conditional_evalue",
    "independent_evalue", "domain_score", "hmm_start", "hmm_end", "alignment_start",
    "alignment_end", "envelope_start", "envelope_end", "posterior_accuracy", "description",
)


def parse_domtblout(path: Path) -> list[dict[str, str]]:
    """Read hmmscan ``--domtblout`` output and order domains along each protein."""
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\n").split(maxsplit=22)
            if len(fields) != 23:
                raise ValueError(f"Expected 23 domtblout fields at {path}:{line_number}")
            rows.append(dict(zip(PFAM_FIELDS, (
                fields[3], fields[0], fields[1].split(".", 1)[0], fields[2], fields[5],
                fields[6], fields[7], fields[9], fields[10], fields[11], fields[12], fields[13],
                fields[15], fields[16], fields[17], fields[18], fields[19], fields[20], fields[21],
                fields[22],
            ), strict=True)))
    return sorted(rows, key=lambda row: (row["gene_id"], int(row["alignment_start"]), int(row["alignment_end"])))


def summarize_domains(rows: list[dict[str, str]], target_ids: set[str]) -> dict[str, object]:
    by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_gene[row["gene_id"]].append(row)
    architectures = {
        gene_id: [
            {
                "pfam_accession": row["pfam_accession"],
                "pfam_name": row["pfam_name"],
                "alignment_start": int(row["alignment_start"]),
                "alignment_end": int(row["alignment_end"]),
                "independent_evalue": row["independent_evalue"],
            }
            for row in by_gene.get(gene_id, [])
        ]
        for gene_id in sorted(target_ids)
    }
    return {
        "target_protein_count": len(target_ids),
        "proteins_with_pfam_domain": len(by_gene),
        "domain_hit_count": len(rows),
        "unique_pfam_accessions": len({row["pfam_accession"] for row in rows}),
        "hits_per_gene": dict(sorted(Counter(row["gene_id"] for row in rows).items())),
        "architectures": architectures,
    }


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PFAM_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_summary(summary: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
