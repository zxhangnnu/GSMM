"""Conservative HX-308 to Hondaea fermentalgiana protein evidence.

The public FCC1311 proteome is a near-species reference, not an accession
registry for HX-308.  This module therefore keeps public UniProt and ORF
identifiers in explicitly homolog-only fields and never promotes them to
standard HX-308 gene accessions.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


DIAMOND_FIELDS = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen",
    "slen",
)


def normalize_uniprot_identifier(identifier: str) -> str:
    """Return the accession from UniProt FASTA identifiers."""
    token = identifier.strip().split()[0]
    fields = token.split("|")
    if len(fields) >= 3 and fields[0] in {"sp", "tr"} and fields[1]:
        return fields[1]
    return token


def read_fasta_sequences(
    path: Path, *, normalize_uniprot: bool = False,
) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                identifier = line[1:].split()[0]
                current = (
                    normalize_uniprot_identifier(identifier)
                    if normalize_uniprot else identifier
                )
                if current in sequences:
                    raise ValueError(f"Duplicate FASTA identifier {current!r}")
                sequences[current] = []
            elif current is None:
                raise ValueError(f"Sequence before first header at {path}:{line_number}")
            else:
                sequences[current].append(line)
    return {identifier: "".join(parts) for identifier, parts in sequences.items()}


@dataclass(frozen=True)
class DiamondHit:
    query: str
    subject: str
    pident: float
    alignment_length: int
    mismatch: int
    gapopen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    query_length: int
    subject_length: int

    @property
    def query_coverage(self) -> float:
        aligned_query_residues = abs(self.qend - self.qstart) + 1
        return min(100.0, 100.0 * aligned_query_residues / self.query_length)

    @property
    def subject_coverage(self) -> float:
        aligned_subject_residues = abs(self.send - self.sstart) + 1
        return min(100.0, 100.0 * aligned_subject_residues / self.subject_length)


def read_diamond_hits(
    path: Path,
    *,
    normalize_query_uniprot: bool = False,
    normalize_subject_uniprot: bool = False,
) -> dict[str, list[DiamondHit]]:
    """Read DIAMOND rows and retain the best HSP for each query-subject pair."""
    best_pair: dict[tuple[str, str], DiamondHit] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t", fieldnames=DIAMOND_FIELDS)
        for row in reader:
            query = (
                normalize_uniprot_identifier(row["qseqid"])
                if normalize_query_uniprot else row["qseqid"]
            )
            subject = (
                normalize_uniprot_identifier(row["sseqid"])
                if normalize_subject_uniprot else row["sseqid"]
            )
            hit = DiamondHit(
                query=query,
                subject=subject,
                pident=float(row["pident"]),
                alignment_length=int(row["length"]),
                mismatch=int(row["mismatch"]),
                gapopen=int(row["gapopen"]),
                qstart=int(row["qstart"]),
                qend=int(row["qend"]),
                sstart=int(row["sstart"]),
                send=int(row["send"]),
                evalue=float(row["evalue"]),
                bitscore=float(row["bitscore"]),
                query_length=int(row["qlen"]),
                subject_length=int(row["slen"]),
            )
            key = (query, subject)
            previous = best_pair.get(key)
            if previous is None or (
                hit.bitscore, -hit.evalue, hit.alignment_length
            ) > (
                previous.bitscore, -previous.evalue, previous.alignment_length
            ):
                best_pair[key] = hit

    grouped: dict[str, list[DiamondHit]] = defaultdict(list)
    for hit in best_pair.values():
        grouped[hit.query].append(hit)
    for hits in grouped.values():
        hits.sort(
            key=lambda hit: (
                -hit.bitscore, hit.evalue, -hit.alignment_length, hit.subject
            )
        )
    return dict(grouped)


def read_uniprot_annotations(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Entry", "Gene Names", "Protein names", "Organism (ID)"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"Missing required UniProt columns in {path}")
        rows = {row["Entry"]: row for row in reader}
    if "" in rows:
        raise ValueError("UniProt annotation table contains an empty accession")
    return rows


def _unique_best(hits: list[DiamondHit]) -> bool:
    return bool(hits) and (
        len(hits) == 1 or hits[1].bitscore < hits[0].bitscore - 1e-9
    )


def _near_best(hits: list[DiamondHit], ratio: float) -> list[DiamondHit]:
    if not hits:
        return []
    threshold = hits[0].bitscore * ratio
    return [hit for hit in hits if hit.bitscore + 1e-9 >= threshold]


def _evidence_class(
    hit: DiamondHit,
    *,
    reciprocal: bool,
    sequence_identical: bool,
    ambiguous: bool,
) -> str:
    if ambiguous:
        return "ambiguous_near_best_or_tied"
    if sequence_identical and reciprocal:
        return "full_length_sequence_identical_rbh"
    if reciprocal and (
        hit.pident >= 95.0
        and hit.query_coverage >= 95.0
        and hit.subject_coverage >= 95.0
    ):
        return "strict_near_identical_rbh"
    if reciprocal and (
        hit.pident >= 80.0
        and hit.query_coverage >= 90.0
        and hit.subject_coverage >= 90.0
    ):
        return "high_confidence_rbh"
    if reciprocal and (
        hit.pident >= 50.0
        and hit.query_coverage >= 70.0
        and hit.subject_coverage >= 70.0
    ):
        return "supported_rbh"
    if reciprocal:
        return "partial_or_divergent_rbh"
    return "one_way_best_hit"


def classify_hx308_to_hondaea(
    hx_sequences: dict[str, str],
    hondaea_sequences: dict[str, str],
    hx_to_hondaea: dict[str, list[DiamondHit]],
    hondaea_to_hx: dict[str, list[DiamondHit]],
    annotations: dict[str, dict[str, str]],
    *,
    near_best_ratio: float = 0.95,
) -> list[dict[str, object]]:
    """Classify every HX-308 protein against the public FCC1311 proteome."""
    rows: list[dict[str, object]] = []
    for hx_id in sorted(hx_sequences):
        hits = hx_to_hondaea.get(hx_id, [])
        if not hits:
            rows.append({
                "hx308_gene_id": hx_id,
                "evidence_class": "no_hit",
                "reciprocal_best": "false",
                "full_length_sequence_identical": "false",
                "hondaea_uniprot_accession": "",
                "hondaea_orf_id": "",
                "hondaea_protein_name": "",
                "hondaea_ec": "",
                "hondaea_go_ids": "",
                "pident": "",
                "alignment_length": "",
                "hx308_length": len(hx_sequences[hx_id]),
                "hondaea_length": "",
                "hx308_coverage_pct": "",
                "hondaea_coverage_pct": "",
                "evalue": "",
                "bitscore": "",
                "near_best_count": 0,
                "near_best_accessions": "",
                "reverse_near_best_count": 0,
                "reverse_near_best_hx308_ids": "",
                "near_best_ratio": near_best_ratio,
                "accession_semantics": "reference_homolog_only_not_HX308_accession",
            })
            continue

        best = hits[0]
        reverse = hondaea_to_hx.get(best.subject, [])
        near = _near_best(hits, near_best_ratio)
        reverse_near = _near_best(reverse, near_best_ratio)
        raw_reciprocal = (
            _unique_best(hits)
            and _unique_best(reverse)
            and reverse[0].subject == hx_id
        )
        ambiguous = (
            len(near) > 1
            or len(reverse_near) > 1
            or not _unique_best(hits)
            or not _unique_best(reverse)
        )
        reciprocal = raw_reciprocal and not ambiguous
        sequence_identical = (
            best.subject in hondaea_sequences
            and hx_sequences[hx_id] == hondaea_sequences[best.subject]
        )
        metadata = annotations.get(best.subject, {})
        rows.append({
            "hx308_gene_id": hx_id,
            "evidence_class": _evidence_class(
                best,
                reciprocal=reciprocal,
                sequence_identical=sequence_identical,
                ambiguous=ambiguous,
            ),
            "reciprocal_best": str(reciprocal).lower(),
            "full_length_sequence_identical": str(sequence_identical).lower(),
            "hondaea_uniprot_accession": best.subject,
            "hondaea_orf_id": metadata.get("Gene Names", ""),
            "hondaea_protein_name": metadata.get("Protein names", ""),
            "hondaea_ec": metadata.get("EC number", ""),
            "hondaea_go_ids": metadata.get("Gene Ontology IDs", ""),
            "pident": f"{best.pident:.3f}",
            "alignment_length": best.alignment_length,
            "hx308_length": best.query_length,
            "hondaea_length": best.subject_length,
            "hx308_coverage_pct": f"{best.query_coverage:.3f}",
            "hondaea_coverage_pct": f"{best.subject_coverage:.3f}",
            "evalue": f"{best.evalue:.6g}",
            "bitscore": f"{best.bitscore:.3f}",
            "near_best_count": len(near),
            "near_best_accessions": ";".join(hit.subject for hit in near),
            "reverse_near_best_count": len(reverse_near),
            "reverse_near_best_hx308_ids": ";".join(
                hit.subject for hit in reverse_near
            ),
            "near_best_ratio": near_best_ratio,
            "accession_semantics": "reference_homolog_only_not_HX308_accession",
        })
    return rows


def accepted_reference_rows(
    rows: Iterable[dict[str, object]],
) -> dict[str, dict[str, object]]:
    """Return unique RBH evidence safe for homolog-only model annotation."""
    return {
        str(row["hx308_gene_id"]): row
        for row in rows
        if str(row["evidence_class"]).endswith("_rbh")
    }
