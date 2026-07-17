#!/usr/bin/env python3
"""Split TMbed input into amino-acid-balanced GPU batches."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.localization import read_fasta, split_fasta_balanced, write_tsv  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--batches", type=int, default=2)
    args = parser.parse_args()
    rows = split_fasta_balanced(
        read_fasta(args.fasta),
        args.output_directory,
        batch_count=args.batches,
    )
    write_tsv(rows, args.manifest)
    print("; ".join(
        f"batch {row['batch_id']}: {row['protein_chunk_count']} chunks/{row['amino_acid_count']} aa"
        for row in rows
    ))


if __name__ == "__main__":
    main()
