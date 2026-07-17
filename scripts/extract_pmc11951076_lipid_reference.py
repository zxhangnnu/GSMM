#!/usr/bin/env python3
"""Extract the official PMC11951076 Table S2 protein set to FASTA plus metadata."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

from openpyxl import load_workbook


VALID_AA = re.compile(r"^[ABCDEFGHIKLMNPQRSTVWXYZ*?]+$")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    args = parser.parse_args()
    ws = load_workbook(args.workbook, read_only=True, data_only=True)["Table S2"]
    args.fasta.parent.mkdir(parents=True, exist_ok=True)
    args.metadata.parent.mkdir(parents=True, exist_ok=True)
    species_type = ""
    metadata_rows = []
    fasta_lines = []
    for row_number, row in enumerate(ws.iter_rows(min_row=8, values_only=True), 8):
        species, gene_name, accession, sequence = row[:4]
        if species:
            species_type = " ".join(str(species).split())
        if not gene_name or not sequence:
            continue
        sequence = re.sub(r"\s+", "", str(sequence)).upper()
        if not VALID_AA.fullmatch(sequence):
            raise ValueError(f"Unexpected residue in Table S2 row {row_number}")
        sequence = sequence.replace("?", "X")
        reference_id = f"PMC11951076_S2_R{row_number:04d}"
        fasta_lines.extend((f">{reference_id} {gene_name}", sequence))
        metadata_rows.append({
            "reference_id": reference_id,
            "table_s2_row": str(row_number),
            "species_type": species_type,
            "gene_name": str(gene_name).strip(),
            "accession": str(accession or "").strip(),
            "protein_length_aa": str(len(sequence)),
            "contains_ambiguous_residue": str("X" in sequence).lower(),
        })
    args.fasta.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")
    with args.metadata.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(metadata_rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(metadata_rows)
    if len(metadata_rows) != 375:
        raise RuntimeError(f"Expected 375 Table S2 protein rows, observed {len(metadata_rows)}")


if __name__ == "__main__":
    main()
