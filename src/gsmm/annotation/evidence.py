"""Normalize the HX-308 annotation summary into model-building evidence."""

from __future__ import annotations

import csv
import json
import re
from collections import Counter
from pathlib import Path
from typing import Iterable


EXPECTED_COLUMNS = (
    "Gene_id", "Locus", "nr", "SwissProt", "KEGG", "KOG", "TCDB", "GO",
    "PHI", "DFVF", "P450", "Secretory_Protein", "CAZy", "Pfam",
)
KO_PATTERN = re.compile(r"\bK\d{5}\b")
GO_PATTERN = re.compile(r"\bGO:\d{7}\b")
PFAM_PATTERN = re.compile(r"\bPF\d{5}\b")
EC_PATTERN = re.compile(r"\b(?:EC[: ]*)?(\d+\.(?:\d+|-|n)\.(?:\d+|-|n)\.(?:\d+|-|n))\b", re.I)
ACCESSION_PATTERN = re.compile(r"^[A-Z0-9_.-]+")


def clean_cell(value: str) -> str:
    value = value.strip()
    if value.startswith("{") and value.endswith("}"):
        value = value[1:-1].strip()
    return "" if value in {"", "NA"} else value


def unique_matches(pattern: re.Pattern[str], text: str) -> list[str]:
    matches = pattern.findall(text)
    if matches and isinstance(matches[0], tuple):
        matches = [item[0] for item in matches]
    return sorted(set(matches))


def first_accession(text: str) -> str:
    match = ACCESSION_PATTERN.match(text)
    return match.group(0) if match else ""


def tcdb_accession(text: str) -> str:
    if text.startswith("gnl|TC-DB|"):
        return text.split(";", 1)[0].removeprefix("gnl|TC-DB|")
    return first_accession(text)


def read_annotation_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        raw_header = next(reader)
        next(reader)  # The supplier's aggregate Annotation_num row.
        header = [clean_cell(column) for column in raw_header]
        if tuple(header) != EXPECTED_COLUMNS:
            raise ValueError(f"Unexpected annotation columns: {header}")
        rows = []
        for line_number, values in enumerate(reader, 3):
            if len(values) != len(header):
                raise ValueError(f"Expected {len(header)} fields at line {line_number}, got {len(values)}")
            rows.append({key: clean_cell(value) for key, value in zip(header, values)})
    return rows


def normalize_row(row: dict[str, str], excluded_gene_ids: set[str]) -> dict[str, str]:
    kegg = row["KEGG"]
    normalized = {
        "gene_id": row["Gene_id"],
        "locus": row["Locus"],
        "nr_accession": first_accession(row["nr"]),
        "swissprot_accession": first_accession(row["SwissProt"]),
        "ko_ids": ";".join(unique_matches(KO_PATTERN, kegg)),
        "ec_numbers": ";".join(unique_matches(EC_PATTERN, " ".join(row.values()))),
        "tcdb_accession": tcdb_accession(row["TCDB"]),
        "go_ids": ";".join(unique_matches(GO_PATTERN, row["GO"])),
        "pfam_ids": ";".join(unique_matches(PFAM_PATTERN, row["Pfam"])),
        "has_kegg": str(bool(kegg)).lower(),
        "has_kog": str(bool(row["KOG"])).lower(),
        "has_tcdb": str(bool(row["TCDB"])).lower(),
        "has_p450": str(bool(row["P450"])).lower(),
        "has_secretory_prediction": str(bool(row["Secretory_Protein"])).lower(),
        "has_cazy": str(bool(row["CAZy"])).lower(),
        "excluded_from_metabolic_gpr": str(row["Gene_id"] in excluded_gene_ids).lower(),
        "exclusion_reason": "boundary_frameshift_transposon" if row["Gene_id"] in excluded_gene_ids else "",
    }
    direct = any(
        normalized[field] not in {"", "false"}
        for field in ("ko_ids", "ec_numbers", "tcdb_accession", "has_p450", "has_cazy")
    )
    supporting = bool(normalized["swissprot_accession"] or normalized["pfam_ids"] or normalized["go_ids"])
    if normalized["excluded_from_metabolic_gpr"] == "true":
        tier = "excluded"
    elif direct:
        tier = "direct_identifier"
    elif supporting:
        tier = "supporting_annotation"
    else:
        tier = "unresolved"
    normalized["annotation_evidence_tier"] = tier
    return normalized


def summarize(rows: Iterable[dict[str, str]]) -> dict[str, object]:
    rows = list(rows)
    tiers = Counter(row["annotation_evidence_tier"] for row in rows)
    return {
        "gene_count": len(rows),
        "evidence_tiers": dict(sorted(tiers.items())),
        "genes_with_ko": sum(bool(row["ko_ids"]) for row in rows),
        "unique_ko_ids": len({item for row in rows for item in row["ko_ids"].split(";") if item}),
        "genes_with_ec": sum(bool(row["ec_numbers"]) for row in rows),
        "unique_ec_numbers": len({item for row in rows for item in row["ec_numbers"].split(";") if item}),
        "genes_with_tcdb": sum(bool(row["tcdb_accession"]) for row in rows),
        "genes_with_pfam": sum(bool(row["pfam_ids"]) for row in rows),
        "genes_with_go": sum(bool(row["go_ids"]) for row in rows),
        "excluded_gene_ids": sorted(
            row["gene_id"] for row in rows if row["excluded_from_metabolic_gpr"] == "true"
        ),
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
