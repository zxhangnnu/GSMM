"""Merge supplier/KOfam consensus with eggNOG KO evidence for candidate recall.

The resulting union is a candidate evidence table.  Disjoint KO calls are kept
and labelled; they are never silently promoted to accepted GPRs.
"""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path


FIELDS = (
    "gene_id", "ko_id", "sources", "evidence_status", "consensus_present",
    "eggnog_present", "comparison_class", "disjoint_conflict",
    "consensus_evidence_status", "kofam_threshold", "kofam_score",
    "kofam_score_to_threshold", "kofam_e_value",
    "excluded_from_metabolic_gpr",
)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _split(value: str) -> set[str]:
    return {item for item in value.split(";") if item}


def merge_full_ko_evidence(
    consensus_path: Path,
    comparison_path: Path,
) -> list[dict[str, str]]:
    """Return a provenance-rich KO union without resolving source conflicts."""
    consensus_rows = _read_tsv(consensus_path)
    comparison_rows = _read_tsv(comparison_path)
    consensus = {(row["gene_id"], row["ko_id"]): row for row in consensus_rows}
    comparison = {row["gene_id"]: row for row in comparison_rows}
    if len(comparison) != len(comparison_rows):
        raise ValueError("Duplicate gene_id in eggNOG KO comparison")

    rows: list[dict[str, str]] = []
    for gene_id, audit in sorted(comparison.items()):
        consensus_kos = _split(audit["consensus_ko_ids"])
        eggnog_kos = _split(audit["eggnog_ko_ids"])
        disjoint = audit["comparison_class"] == "disjoint_conflict"
        for ko_id in sorted(consensus_kos | eggnog_kos):
            prior = consensus.get((gene_id, ko_id), {})
            in_consensus = ko_id in consensus_kos
            in_eggnog = ko_id in eggnog_kos
            sources = _split(prior.get("sources", ""))
            if in_eggnog:
                sources.add("eggNOG-mapper-2.1.15/eggNOG-5.0.2")
            if in_consensus and in_eggnog:
                status = "cross_source_eggnog_supported"
            elif in_eggnog and disjoint:
                status = "eggnog_only_disjoint_conflict_candidate"
            elif in_consensus and disjoint:
                status = "consensus_only_disjoint_conflict_candidate"
            elif in_eggnog:
                status = "eggnog_only_candidate"
            else:
                status = prior.get("evidence_status", "consensus_only_candidate")
            rows.append({
                "gene_id": gene_id,
                "ko_id": ko_id,
                "sources": ";".join(sorted(sources)),
                "evidence_status": status,
                "consensus_present": str(in_consensus).lower(),
                "eggnog_present": str(in_eggnog).lower(),
                "comparison_class": audit["comparison_class"],
                "disjoint_conflict": str(disjoint).lower(),
                "consensus_evidence_status": prior.get("evidence_status", ""),
                "kofam_threshold": prior.get("kofam_threshold", ""),
                "kofam_score": prior.get("kofam_score", ""),
                "kofam_score_to_threshold": prior.get("kofam_score_to_threshold", ""),
                "kofam_e_value": prior.get("kofam_e_value", ""),
                "excluded_from_metabolic_gpr": prior.get(
                    "excluded_from_metabolic_gpr", "false"
                ),
            })
    missing = sorted({gene for gene, _ in consensus} - set(comparison))
    if missing:
        raise ValueError(f"Consensus genes absent from eggNOG comparison: {missing[:5]}")
    return rows


def summarize_full_ko_evidence(rows: list[dict[str, str]]) -> dict[str, object]:
    genes = {row["gene_id"] for row in rows}
    return {
        "gene_ko_pairs": len(rows),
        "genes_with_any_ko": len(genes),
        "unique_ko_ids": len({row["ko_id"] for row in rows}),
        "evidence_status_counts": dict(sorted(Counter(
            row["evidence_status"] for row in rows
        ).items())),
        "disjoint_conflict_genes": len({
            row["gene_id"] for row in rows if row["disjoint_conflict"] == "true"
        }),
        "eggnog_only_genes": len({
            row["gene_id"] for row in rows
            if row["eggnog_present"] == "true" and row["consensus_present"] == "false"
            and all(
                other["consensus_present"] == "false"
                for other in rows if other["gene_id"] == row["gene_id"]
            )
        }),
        "interpretation": (
            "This is a high-recall KO candidate union. Disjoint calls remain conflicts; "
            "KO evidence alone never accepts reaction chemistry, compartment, or GPR logic."
        ),
    }


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(payload: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
