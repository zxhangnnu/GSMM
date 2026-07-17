"""Map reference-model GPR leaves to HX-308 candidates without accepting them blindly."""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable


KO_PATTERN = re.compile(r"K\d{5}")


def read_hx_ko_consensus(path: Path) -> tuple[dict[str, list[dict[str, str]]], dict[str, set[str]]]:
    """Index non-excluded HX-308 KO evidence by KO and by gene."""
    by_ko: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_gene: dict[str, set[str]] = defaultdict(set)
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("excluded_from_metabolic_gpr", "false").lower() == "true":
                continue
            by_ko[row["ko_id"]].append(row)
            by_gene[row["gene_id"]].add(row["ko_id"])
    for rows in by_ko.values():
        rows.sort(key=lambda row: (-evidence_rank(row["evidence_status"]), row["gene_id"]))
    return dict(by_ko), dict(by_gene)


def read_template_gene_workbook(path: Path) -> dict[str, dict[str, str]]:
    """Read the author-supplied iVS1191 gene reannotation workbook."""
    from openpyxl import load_workbook

    workbook = load_workbook(path, read_only=True, data_only=True)
    worksheet = workbook.active
    rows = worksheet.iter_rows(values_only=True)
    header = [str(value).strip() if value is not None else "" for value in next(rows)]
    records: dict[str, dict[str, str]] = {}
    for values in rows:
        row = {
            key: "" if value is None else str(value).strip()
            for key, value in zip(header, values)
        }
        gene_id = row.get("Gene ID", "")
        if gene_id:
            records[gene_id] = row
    return records


def evidence_rank(status: str) -> int:
    return {
        "cross_source_supported": 3,
        "kofam_only": 2,
        "supplier_only_unconfirmed_by_kofam": 1,
    }.get(status, 0)


def template_gene_kos(record: dict[str, str]) -> set[str]:
    return set(KO_PATTERN.findall(record.get("KEGG Orthology", "")))


def hx_candidates_for_template_gene(
    template_gene: str,
    template_records: dict[str, dict[str, str]],
    hx_by_ko: dict[str, list[dict[str, str]]],
) -> list[dict[str, str]]:
    """Return every HX candidate sharing a KO, retaining ambiguity for later adjudication."""
    candidates: dict[tuple[str, str], dict[str, str]] = {}
    record = template_records.get(template_gene, {})
    for ko_id in sorted(template_gene_kos(record)):
        for hx_row in hx_by_ko.get(ko_id, []):
            key = (hx_row["gene_id"], ko_id)
            candidates[key] = {
                "template_gene_id": template_gene,
                "template_ko_id": ko_id,
                "template_gene_name": record.get("KEGG name", ""),
                "template_localization": record.get("Localization model", ""),
                "template_comment": record.get("Comments", ""),
                "hx_gene_id": hx_row["gene_id"],
                "hx_ko_id": ko_id,
                "hx_ko_sources": hx_row.get("sources", ""),
                "hx_ko_evidence_status": hx_row.get("evidence_status", ""),
                "mapping_basis": "shared_KO_template_candidate",
            }
    return sorted(
        candidates.values(),
        key=lambda row: (-evidence_rank(row["hx_ko_evidence_status"]), row["hx_gene_id"], row["hx_ko_id"]),
    )


def expand_template_gpr_candidate(
    template_rule: str,
    template_genes: Iterable[str],
    candidates_by_template_gene: dict[str, list[dict[str, str]]],
) -> str:
    """Expand a template rule to an explicitly unresolved HX candidate expression.

    The result is evidence for curation, not an accepted GPR. ``UNRESOLVED[...]``
    markers deliberately make incomplete expressions unsuitable for SBML export.
    """
    expanded = template_rule
    for template_gene in sorted(set(template_genes), key=len, reverse=True):
        hx_genes = sorted({row["hx_gene_id"] for row in candidates_by_template_gene.get(template_gene, [])})
        replacement = (
            "(" + " or ".join(hx_genes) + ")"
            if hx_genes
            else f"UNRESOLVED[{template_gene}]"
        )
        expanded = re.sub(rf"(?<![A-Za-z0-9_.]){re.escape(template_gene)}(?![A-Za-z0-9_.])", replacement, expanded)
    return expanded


def reaction_template_status(template_genes: set[str], mapped_genes: set[str]) -> str:
    if not template_genes:
        return "no_template_gpr"
    if mapped_genes == template_genes:
        return "all_template_leaves_have_KO_candidates"
    if mapped_genes:
        return "partial_template_leaf_mapping"
    return "no_template_leaf_mapping"
