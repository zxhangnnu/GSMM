"""Conservative Aurli1-to-HX-308 protein orthology evidence.

The classifier distinguishes strict reciprocal best hits from one-way and
near-best-paralog evidence.  These mappings are evidence for GPR curation,
not accepted GPR assignments.
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


DIAMOND_FIELDS = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen",
    "slen", "qcovhsp", "scovhsp",
)


def normalize_aurli1_id(identifier: str) -> str:
    """Convert JGI FASTA IDs to the model gene-product convention."""
    token = identifier.strip().split()[0]
    if token.startswith("Aurli1_"):
        return token
    fields = token.split("|")
    if len(fields) >= 3 and fields[1] == "Aurli1" and fields[2]:
        return f"Aurli1_{fields[2]}"
    return token


def fasta_ids(path: Path, *, aurli1: bool = False) -> tuple[str, ...]:
    ids: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                identifier = line[1:].split()[0]
                ids.append(normalize_aurli1_id(identifier) if aurli1 else identifier)
    return tuple(ids)


@dataclass(frozen=True)
class DiamondHit:
    query: str
    subject: str
    pident: float
    alignment_length: int
    evalue: float
    bitscore: float
    query_length: int
    subject_length: int
    query_coverage: float
    subject_coverage: float

    @property
    def quality_tier(self) -> str:
        if (
            self.pident >= 30.0
            and self.alignment_length >= 50
            and self.query_coverage >= 50.0
            and self.subject_coverage >= 50.0
        ):
            return "high_coverage"
        return "partial_or_low_identity"


def read_diamond_hits(
    path: Path,
    *,
    normalize_query_aurli1: bool = False,
    normalize_subject_aurli1: bool = False,
) -> dict[str, list[DiamondHit]]:
    grouped: dict[str, list[DiamondHit]] = defaultdict(list)
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t", fieldnames=DIAMOND_FIELDS)
        for row in reader:
            query = normalize_aurli1_id(row["qseqid"]) if normalize_query_aurli1 else row["qseqid"]
            subject = normalize_aurli1_id(row["sseqid"]) if normalize_subject_aurli1 else row["sseqid"]
            grouped[query].append(DiamondHit(
                query=query,
                subject=subject,
                pident=float(row["pident"]),
                alignment_length=int(row["length"]),
                evalue=float(row["evalue"]),
                bitscore=float(row["bitscore"]),
                query_length=int(row["qlen"]),
                subject_length=int(row["slen"]),
                query_coverage=float(row["qcovhsp"]),
                subject_coverage=float(row["scovhsp"]),
            ))
    for hits in grouped.values():
        hits.sort(key=lambda hit: (-hit.bitscore, hit.evalue, -hit.query_coverage, hit.subject))
    return dict(grouped)


def near_best_hits(hits: Iterable[DiamondHit], ratio: float = 0.95) -> list[DiamondHit]:
    ordered = sorted(hits, key=lambda hit: (-hit.bitscore, hit.evalue, hit.subject))
    if not ordered:
        return []
    threshold = ordered[0].bitscore * ratio
    return [hit for hit in ordered if hit.bitscore + 1e-9 >= threshold]


def exact_best_is_unique(hits: list[DiamondHit]) -> bool:
    return bool(hits) and (len(hits) == 1 or hits[1].bitscore < hits[0].bitscore - 1e-9)


def classify_aurli1_orthologs(
    aurli1_ids: Iterable[str],
    aurli1_to_hx: dict[str, list[DiamondHit]],
    hx_to_aurli1: dict[str, list[DiamondHit]],
    *,
    near_best_ratio: float = 0.95,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Classify every Aurli1 protein and retain its near-best HX candidates."""
    mappings: list[dict[str, object]] = []
    candidates: list[dict[str, object]] = []
    for aurli_id in sorted(set(aurli1_ids)):
        hits = aurli1_to_hx.get(aurli_id, [])
        near = near_best_hits(hits, near_best_ratio)
        if not hits:
            mappings.append({
                "aurli1_gene_id": aurli_id,
                "classification": "unmapped",
                "quality_tier": "no_hit",
                "best_hx_gene_id": "",
                "reciprocal_best": "false",
                "pident": "", "alignment_length": "", "evalue": "", "bitscore": "",
                "aurli1_length": "", "hx_length": "", "aurli1_coverage": "", "hx_coverage": "",
                "near_best_hx_count": 0, "near_best_hx_gene_ids": "",
                "near_best_bitscore_ratio": near_best_ratio,
                "acceptance_state": "orthology_evidence_only_not_accepted_gpr",
            })
            continue

        best = hits[0]
        reverse = hx_to_aurli1.get(best.subject, [])
        reciprocal = (
            exact_best_is_unique(hits)
            and exact_best_is_unique(reverse)
            and reverse[0].subject == aurli_id
        )
        if reciprocal:
            classification = "rbh"
        elif len(near) > 1 or not exact_best_is_unique(hits):
            classification = "ambiguous"
        else:
            classification = "one_way"

        mappings.append({
            "aurli1_gene_id": aurli_id,
            "classification": classification,
            "quality_tier": best.quality_tier,
            "best_hx_gene_id": best.subject,
            "reciprocal_best": str(reciprocal).lower(),
            "pident": f"{best.pident:.3f}",
            "alignment_length": best.alignment_length,
            "evalue": f"{best.evalue:.6g}",
            "bitscore": f"{best.bitscore:.3f}",
            "aurli1_length": best.query_length,
            "hx_length": best.subject_length,
            "aurli1_coverage": f"{best.query_coverage:.3f}",
            "hx_coverage": f"{best.subject_coverage:.3f}",
            "near_best_hx_count": len(near),
            "near_best_hx_gene_ids": ";".join(hit.subject for hit in near),
            "near_best_bitscore_ratio": near_best_ratio,
            "acceptance_state": "orthology_evidence_only_not_accepted_gpr",
        })
        for rank, hit in enumerate(near, start=1):
            hit_reverse = hx_to_aurli1.get(hit.subject, [])
            hit_reciprocal = (
                exact_best_is_unique(hit_reverse)
                and hit_reverse[0].subject == aurli_id
                and exact_best_is_unique(hits)
                and rank == 1
            )
            candidates.append({
                "aurli1_gene_id": aurli_id,
                "hx_gene_id": hit.subject,
                "near_best_rank": rank,
                "bitscore_ratio_to_best": f"{hit.bitscore / best.bitscore:.6f}",
                "reciprocal_best": str(hit_reciprocal).lower(),
                "quality_tier": hit.quality_tier,
                "pident": f"{hit.pident:.3f}",
                "alignment_length": hit.alignment_length,
                "evalue": f"{hit.evalue:.6g}",
                "bitscore": f"{hit.bitscore:.3f}",
                "aurli1_length": hit.query_length,
                "hx_length": hit.subject_length,
                "aurli1_coverage": f"{hit.query_coverage:.3f}",
                "hx_coverage": f"{hit.subject_coverage:.3f}",
                "acceptance_state": "orthology_evidence_only_not_accepted_gpr",
            })
    return mappings, candidates


def expand_aurli1_candidate_expression(
    rule: str,
    genes: Iterable[str],
    mappings: dict[str, dict[str, str]],
) -> str:
    """Render evidence safely, without inventing Boolean logic for ambiguity."""
    expanded = rule
    for gene in sorted(set(genes), key=len, reverse=True):
        row = mappings.get(gene, {})
        classification = row.get("classification", "unmapped")
        hx = row.get("best_hx_gene_id", "")
        if classification == "rbh" and hx:
            replacement = f"RBH_CANDIDATE[{gene}=>{hx}]"
        elif classification == "one_way" and hx:
            replacement = f"ONE_WAY_CANDIDATE[{gene}=>{hx}]"
        elif classification == "ambiguous":
            replacement = f"AMBIGUOUS_CANDIDATES[{gene}=>{row.get('near_best_hx_gene_ids', '')}]"
        else:
            replacement = f"UNRESOLVED[{gene}]"
        expanded = re.sub(
            rf"(?<![A-Za-z0-9_.:-]){re.escape(gene)}(?![A-Za-z0-9_.:-])",
            lambda _match: replacement,
            expanded,
        )
    return expanded
