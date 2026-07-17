"""Audit and merge the project-owner supplied enhanced HX-308 annotation table."""

from __future__ import annotations

import csv
import json
import re
from collections import Counter
from pathlib import Path


KO_PATTERN = re.compile(r"\bK\d{5}\b")
EXPECTED_COLUMNS = (
    "GeneID", "Gene_name", "chromosome", "strand", "start", "end", "length",
    "GO:BiologicalProcess", "GO:CellularComponent", "GO:MolecularFunction",
    "KEGG_Ortholog", "KEGG_Map", "KOG_Annotation", "NR_Annotation",
    "Swissprot_Annotation",
)


def read_enhanced_table(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != EXPECTED_COLUMNS:
            raise ValueError(f"Unexpected enhanced annotation columns: {reader.fieldnames}")
        return list(reader)


def read_gff_transcripts(path: Path) -> dict[str, tuple[str, str, int, int]]:
    transcripts = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Expected nine GFF fields at {path}:{line_number}")
            if fields[2] != "mRNA":
                continue
            attributes = dict(
                item.split("=", 1) for item in fields[8].rstrip(";").split(";") if "=" in item
            )
            transcripts[attributes["ID"]] = (fields[0], fields[6], int(fields[3]), int(fields[4]))
    return transcripts


def read_normalized_supplier_kos(path: Path) -> tuple[dict[str, set[str]], set[str]]:
    kos = {}
    excluded = set()
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            kos[row["gene_id"]] = {item for item in row["ko_ids"].split(";") if item}
            if row["excluded_from_metabolic_gpr"] == "true":
                excluded.add(row["gene_id"])
    return kos, excluded


def relationship(old: set[str], new: set[str]) -> str:
    if not old and not new:
        return "no_ko"
    if new and not old:
        return "enhanced_only"
    if old and not new:
        return "legacy_only"
    if old == new:
        return "concordant"
    if old < new:
        return "enhanced_extends_legacy"
    if new < old:
        return "legacy_extends_enhanced"
    if old & new:
        return "partial_overlap_conflict"
    return "disjoint_conflict"


def audit_and_merge(
    enhanced_rows: list[dict[str, str]],
    gff_transcripts: dict[str, tuple[str, str, int, int]],
    legacy_kos: dict[str, set[str]],
    excluded_gene_ids: set[str],
) -> tuple[list[dict[str, str]], dict[str, object]]:
    ids = [row["GeneID"] for row in enhanced_rows]
    duplicate_ids = sorted(gene for gene, count in Counter(ids).items() if count > 1)
    enhanced_kos = {row["GeneID"]: set(KO_PATTERN.findall(row["KEGG_Ortholog"])) for row in enhanced_rows}
    coordinate_mismatches = []
    length_mismatches = []
    for row in enhanced_rows:
        gene_id = row["GeneID"]
        observed = (row["chromosome"], row["strand"], int(row["start"]), int(row["end"]))
        if gff_transcripts.get(gene_id) != observed:
            coordinate_mismatches.append(gene_id)
        if int(row["length"]) != int(row["end"]) - int(row["start"]) + 1:
            length_mismatches.append(gene_id)

    pair_rows = []
    relationships = Counter()
    for gene_id in sorted(set(legacy_kos) | set(enhanced_kos)):
        old = legacy_kos.get(gene_id, set())
        new = enhanced_kos.get(gene_id, set())
        relation = relationship(old, new)
        relationships[relation] += 1
        for ko_id in sorted(old | new):
            sources = []
            if ko_id in old:
                sources.append("HX.308.AnnoSummary.xls")
            if ko_id in new:
                sources.append("Gene.Description.Anotation.xls")
            pair_rows.append({
                "gene_id": gene_id,
                "ko_id": ko_id,
                "sources": ";".join(sources),
                "gene_level_relationship": relation,
                "excluded_from_metabolic_gpr": str(gene_id in excluded_gene_ids).lower(),
            })

    union_kos = set().union(*(legacy_kos.get(gene, set()) | enhanced_kos.get(gene, set()) for gene in set(ids)))
    summary = {
        "enhanced_row_count": len(enhanced_rows),
        "enhanced_unique_gene_ids": len(set(ids)),
        "duplicate_gene_ids": duplicate_ids,
        "same_gene_id_set_as_gff": set(ids) == set(gff_transcripts),
        "same_gene_id_set_as_legacy_table": set(ids) == set(legacy_kos),
        "coordinate_mismatch_count": len(coordinate_mismatches),
        "length_mismatch_count": len(length_mismatches),
        "enhanced_genes_with_ko": sum(bool(kos) for kos in enhanced_kos.values()),
        "enhanced_unique_ko_ids": len(set().union(*enhanced_kos.values())),
        "legacy_genes_with_ko": sum(bool(kos) for kos in legacy_kos.values()),
        "legacy_unique_ko_ids": len(set().union(*legacy_kos.values())),
        "merged_genes_with_ko": sum(bool(legacy_kos.get(gene) or enhanced_kos.get(gene)) for gene in set(ids)),
        "merged_unique_ko_ids": len(union_kos),
        "gene_level_relationships": dict(sorted(relationships.items())),
        "gene_ko_evidence_pairs": len(pair_rows),
        "excluded_gene_ids": sorted(excluded_gene_ids),
    }
    return pair_rows, summary


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_summary(summary: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
