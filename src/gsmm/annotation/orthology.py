"""Validate and summarize whole-proteome eggNOG-mapper annotation results."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path


KO_PATTERN = re.compile(r"(?<![A-Z0-9])K\d{5}(?!\d)")
LIPID_TERMS = (
    "fatty acid", "pufa", "polyunsaturated", "polyketide", "acyl-coa",
    "acyl carrier", "acyltransferase", "desaturase", "elongase", "lipase",
    "triacylglycerol", "diacylglycerol", "phospholipid", "glycerolipid",
    "beta-oxidation", "beta oxidation", "peroxisom",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                if not current:
                    raise ValueError(f"Empty FASTA identifier at {path}:{line_number}")
                if current in lengths:
                    raise ValueError(f"Duplicate FASTA identifier {current!r}")
                lengths[current] = 0
            elif current is None:
                raise ValueError(f"Sequence before first FASTA header at {path}:{line_number}")
            else:
                lengths[current] += len(line)
    return lengths


def read_emapper_annotations(path: Path) -> list[dict[str, str]]:
    header: list[str] | None = None
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            if raw_line.startswith("##") or not raw_line.strip():
                continue
            if raw_line.startswith("#"):
                candidate = raw_line[1:].rstrip("\r\n").split("\t")
                if candidate and candidate[0] in {"query", "query_name"}:
                    header = candidate
                continue
            if header is None:
                raise ValueError(f"No eggNOG-mapper header before {path}:{line_number}")
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(
                    f"Expected {len(header)} fields at {path}:{line_number}, got {len(fields)}"
                )
            rows.append(dict(zip(header, fields, strict=True)))
    return rows


def extract_ko_assignments(rows: list[dict[str, str]]) -> dict[str, set[str]]:
    if not rows:
        return {}
    query_key = "query" if "query" in rows[0] else "query_name"
    return {
        row[query_key]: set(KO_PATTERN.findall(row.get("KEGG_ko", "")))
        for row in rows if KO_PATTERN.search(row.get("KEGG_ko", ""))
    }


def compare_ko_assignments(
    eggnog_kos: dict[str, set[str]], consensus_kos: dict[str, set[str]],
) -> list[dict[str, str]]:
    """Build a gene-level audit ledger without treating either KO source as truth."""
    comparison: list[dict[str, str]] = []
    for gene_id in sorted(set(eggnog_kos) | set(consensus_kos)):
        eggnog = eggnog_kos.get(gene_id, set())
        consensus = consensus_kos.get(gene_id, set())
        shared = eggnog & consensus
        if eggnog and not consensus:
            status = "eggnog_only_gene"
        elif consensus and not eggnog:
            status = "consensus_only_gene"
        elif not shared:
            status = "disjoint_conflict"
        elif eggnog == consensus:
            status = "exact_concordance"
        else:
            status = "partial_concordance"
        comparison.append({
            "gene_id": gene_id,
            "consensus_ko_ids": ";".join(sorted(consensus)),
            "eggnog_ko_ids": ";".join(sorted(eggnog)),
            "shared_ko_ids": ";".join(sorted(shared)),
            "eggnog_only_ko_ids": ";".join(sorted(eggnog - consensus)),
            "consensus_only_ko_ids": ";".join(sorted(consensus - eggnog)),
            "comparison_class": status,
        })
    return comparison


def build_priority_evidence_rows(
    protein_lengths: dict[str, int],
    rows: list[dict[str, str]],
    priority_rows: list[dict[str, str]],
) -> list[dict[str, str]]:
    """Join every curated lipid-priority gene to eggNOG evidence, including no-hits."""
    query_key = "query" if rows and "query" in rows[0] else "query_name"
    by_gene = {row[query_key]: row for row in rows}
    output: list[dict[str, str]] = []
    for priority in priority_rows:
        gene_id = priority["gene_id"]
        if gene_id not in protein_lengths:
            raise ValueError(f"Priority gene {gene_id!r} is absent from the protein FASTA")
        annotation = by_gene.get(gene_id, {})
        output.append({
            "gene_id": gene_id,
            "priority_family": priority.get("priority_family", ""),
            "protein_length_aa": str(protein_lengths[gene_id]),
            "eggnog_record_status": "annotated" if annotation else "no_seed_hit",
            "eggnog_seed_ortholog": annotation.get("seed_ortholog", ""),
            "eggnog_max_annot_lvl": annotation.get("max_annot_lvl", ""),
            "eggnog_description": annotation.get("Description", ""),
            "eggnog_preferred_name": annotation.get("Preferred_name", ""),
            "eggnog_ko_ids": ";".join(sorted(
                KO_PATTERN.findall(annotation.get("KEGG_ko", ""))
            )),
            "eggnog_ec": annotation.get("EC", ""),
            "eggnog_pfam": annotation.get("PFAMs", ""),
            "manual_review_requirement": priority.get("manual_review_requirement", ""),
        })
    return output


def select_best_diamond_seed_hits(path: Path) -> list[dict[str, str]]:
    """Select the highest-bitscore eggNOG search hit per query as a 4-column seed table."""
    best: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) != 14:
                raise ValueError(f"Expected 14 DIAMOND fields at {path}:{line_number}")
            query, subject = fields[:2]
            evalue, bitscore = fields[10:12]
            candidate = {
                "query": query, "seed_ortholog": subject,
                "evalue": evalue, "score": bitscore,
            }
            current = best.get(query)
            if current is None or float(bitscore) > float(current["score"]):
                best[query] = candidate
    return [best[query] for query in sorted(best)]


def summarize_emapper(
    protein_lengths: dict[str, int], rows: list[dict[str, str]],
) -> tuple[dict[str, object], list[dict[str, str]]]:
    query_key = "query" if rows and "query" in rows[0] else "query_name"
    result_ids = [row[query_key] for row in rows]
    duplicates = len(result_ids) - len(set(result_ids))
    unknown = sorted(set(result_ids) - set(protein_lengths))
    if duplicates:
        raise ValueError(f"eggNOG output has {duplicates} duplicate query records")
    if unknown:
        raise ValueError(f"eggNOG output has unknown queries: {unknown[:5]}")

    assigned_kos = extract_ko_assignments(rows)
    lipid_rows: list[dict[str, str]] = []
    for row in rows:
        gene_id = row[query_key]
        kos = assigned_kos.get(gene_id, set())
        searchable = " ".join(row.values()).lower()
        matched_terms = sorted({term for term in LIPID_TERMS if term in searchable})
        if matched_terms:
            lipid_rows.append({
                "gene_id": gene_id,
                "protein_length_aa": str(protein_lengths[gene_id]),
                "eggNOG_seed_ortholog": row.get("seed_ortholog", ""),
                "eggNOG_max_annot_lvl": row.get("max_annot_lvl", ""),
                "eggNOG_description": row.get("Description", ""),
                "eggNOG_preferred_name": row.get("Preferred_name", ""),
                "eggNOG_ko_ids": ";".join(sorted(kos)),
                "eggNOG_ec": row.get("EC", ""),
                "eggNOG_pfam": row.get("PFAMs", ""),
                "matched_lipid_terms": ";".join(matched_terms),
            })

    result_set = set(result_ids)
    summary: dict[str, object] = {
        "input_proteins": len(protein_lengths),
        "input_total_amino_acids": sum(protein_lengths.values()),
        "input_sha256": "recorded_by_caller",
        "submitted_queries": len(protein_lengths),
        "queries_with_eggnog_annotation_record": len(result_set),
        "queries_without_eggnog_annotation_record": len(protein_lengths) - len(result_set),
        "annotation_record_fraction": len(result_set) / len(protein_lengths),
        "genes_with_eggnog_ko": len(assigned_kos),
        "unique_eggnog_kos": len(set().union(*assigned_kos.values())) if assigned_kos else 0,
        "lipid_priority_candidates": len(lipid_rows),
        "largest_input_protein_aa": max(protein_lengths.values(), default=0),
        "proteins_at_least_1500_aa": sum(length >= 1500 for length in protein_lengths.values()),
    }
    return summary, sorted(lipid_rows, key=lambda row: row["gene_id"])


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(payload: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
