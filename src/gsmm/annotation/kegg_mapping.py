"""Map gene-level KO evidence to current KEGG reaction, module, and pathway links."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path


def strip_prefix(value: str) -> str:
    return value.split(":", 1)[-1]


def read_links(path: Path, *, target_prefix: str | None = None) -> dict[str, set[str]]:
    links: defaultdict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(row) != 2:
                raise ValueError(f"Expected two fields at {path}:{line_number}")
            ko_id = strip_prefix(row[0])
            if target_prefix is not None and not row[1].startswith(target_prefix):
                continue
            links[ko_id].add(strip_prefix(row[1]))
    return dict(links)


def read_names(path: Path) -> dict[str, str]:
    names = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(row) < 2:
                raise ValueError(f"Expected at least two fields at {path}:{line_number}")
            names[strip_prefix(row[0])] = row[1]
    return names


def read_gene_ko_rows(path: Path) -> list[tuple[str, str, str]]:
    pairs = []
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or [])
        if {"gene_id", "ko_id", "sources", "excluded_from_metabolic_gpr"}.issubset(fields):
            for row in reader:
                if row["excluded_from_metabolic_gpr"] != "true" and row["ko_id"]:
                    pairs.append((row["gene_id"], row["ko_id"], row["sources"]))
        elif {"gene_id", "ko_ids", "excluded_from_metabolic_gpr"}.issubset(fields):
            for row in reader:
                if row["excluded_from_metabolic_gpr"] == "true":
                    continue
                for ko_id in row["ko_ids"].split(";"):
                    if ko_id:
                        pairs.append((row["gene_id"], ko_id, "HX.308.AnnoSummary.xls"))
        else:
            raise ValueError("Evidence table lacks either normalized or gene-KO pair columns")
    return pairs


def join_named(ids: set[str], names: dict[str, str]) -> str:
    return ";".join(f"{item}|{names.get(item, '')}" for item in sorted(ids))


def map_gene_kos(
    gene_ko_pairs: list[tuple[str, str, str]],
    reactions: dict[str, set[str]],
    enzymes: dict[str, set[str]],
    modules: dict[str, set[str]],
    pathways: dict[str, set[str]],
    reaction_names: dict[str, str],
    module_names: dict[str, str],
    pathway_names: dict[str, str],
) -> list[dict[str, str]]:
    rows = []
    for gene_id, ko_id, source in sorted(set(gene_ko_pairs)):
        reaction_ids = reactions.get(ko_id, set())
        module_ids = modules.get(ko_id, set())
        pathway_ids = pathways.get(ko_id, set())
        rows.append({
            "gene_id": gene_id,
            "ko_id": ko_id,
            "ko_source": source,
            "reaction_ids": ";".join(sorted(reaction_ids)),
            "reaction_names": join_named(reaction_ids, reaction_names),
            "ec_numbers": ";".join(sorted(enzymes.get(ko_id, set()))),
            "module_ids": ";".join(sorted(module_ids)),
            "module_names": join_named(module_ids, module_names),
            "pathway_ids": ";".join(sorted(pathway_ids)),
            "pathway_names": join_named(pathway_ids, pathway_names),
            "has_kegg_reaction": str(bool(reaction_ids)).lower(),
        })
    return rows


def summarize_mappings(rows: list[dict[str, str]]) -> dict[str, object]:
    def items(field: str) -> set[str]:
        return {item for row in rows for item in row[field].split(";") if item}

    genes = {row["gene_id"] for row in rows}
    reaction_genes = {row["gene_id"] for row in rows if row["has_kegg_reaction"] == "true"}
    return {
        "gene_ko_pairs": len(rows),
        "genes_with_ko": len(genes),
        "unique_ko_ids": len({row["ko_id"] for row in rows}),
        "genes_with_reaction_link": len(reaction_genes),
        "unique_reaction_ids": len(items("reaction_ids")),
        "unique_ec_numbers_from_ko": len(items("ec_numbers")),
        "modules_touched_not_completeness": len(items("module_ids")),
        "reference_pathways_touched": len(items("pathway_ids")),
        "interpretation": (
            "KO links generate reaction candidates only; reaction direction, substrate specificity, "
            "compartment, complex subunits, and GPR logic require independent curation."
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
