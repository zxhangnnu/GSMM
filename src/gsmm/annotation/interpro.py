"""Parse InterProScan TSV output into auditable protein-domain summaries."""

from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path


FIELDS = (
    "protein_id", "sequence_md5", "protein_length", "analysis", "signature_accession",
    "signature_description", "start", "end", "score", "status", "date",
    "interpro_accession", "interpro_description", "go_terms", "pathways",
)


def read_interpro_tsv(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(newline="", encoding="utf-8") as handle:
        for values in csv.reader(handle, delimiter="\t"):
            if not values:
                continue
            if len(values) > len(FIELDS):
                raise ValueError(f"InterProScan row has {len(values)} columns, expected at most {len(FIELDS)}")
            values.extend([""] * (len(FIELDS) - len(values)))
            row = dict(zip(FIELDS, values))
            for key in ("score", "interpro_accession", "interpro_description", "go_terms", "pathways"):
                if row[key] == "-":
                    row[key] = ""
            rows.append(row)
    return rows


def summarize_interpro(rows: list[dict[str, str]], expected_ids: set[str]) -> dict[str, object]:
    observed = {row["protein_id"] for row in rows}
    unexpected = sorted(observed - expected_ids)
    if unexpected:
        raise ValueError(f"InterProScan contains unexpected protein IDs: {unexpected[:5]}")
    analyses = Counter(row["analysis"] for row in rows)
    interpro_by_gene: dict[str, set[str]] = defaultdict(set)
    go_by_gene: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        if row["interpro_accession"]:
            interpro_by_gene[row["protein_id"]].add(row["interpro_accession"])
        if row["go_terms"]:
            go_by_gene[row["protein_id"]].update(term for term in row["go_terms"].split("|") if term)
    return {
        "expected_proteins": len(expected_ids),
        "proteins_with_any_match": len(observed),
        "proteins_without_any_match": sorted(expected_ids - observed),
        "match_rows": len(rows),
        "analysis_match_counts": dict(sorted(analyses.items())),
        "unique_signature_accessions": len({row["signature_accession"] for row in rows}),
        "proteins_with_interpro_entry": len(interpro_by_gene),
        "unique_interpro_accessions": len({entry for entries in interpro_by_gene.values() for entry in entries}),
        "proteins_with_go_terms": len(go_by_gene),
    }


def protein_architectures(rows: list[dict[str, str]], gene_ids: set[str]) -> dict[str, list[dict[str, str]]]:
    result: dict[str, list[dict[str, str]]] = {gene_id: [] for gene_id in sorted(gene_ids)}
    for row in rows:
        if row["protein_id"] in result:
            result[row["protein_id"]].append(row)
    for architecture in result.values():
        architecture.sort(key=lambda row: (int(row["start"]), int(row["end"]), row["analysis"], row["signature_accession"]))
    return result
