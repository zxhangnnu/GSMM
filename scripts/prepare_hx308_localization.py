#!/usr/bin/env python3
"""Prepare sanitized and long-protein-aware FASTA inputs for localization tools."""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.localization import (  # noqa: E402
    read_fasta,
    sha256_file,
    write_json,
    write_sanitized_and_chunked_fasta,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--sanitized", type=Path, required=True)
    parser.add_argument("--chunked", type=Path, required=True)
    parser.add_argument("--chunk-map", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--max-chunk-length", type=int, default=4000)
    parser.add_argument("--overlap", type=int, default=400)
    args = parser.parse_args()

    records = read_fasta(args.protein)
    chunks = write_sanitized_and_chunked_fasta(
        records,
        args.sanitized,
        args.chunked,
        args.chunk_map,
        max_chunk_length=args.max_chunk_length,
        overlap=args.overlap,
    )
    chunk_counts = Counter(row["gene_id"] for row in chunks)
    write_json({
        "protein_path": args.protein.as_posix(),
        "protein_sha256": sha256_file(args.protein),
        "protein_count": len(records),
        "total_amino_acids": sum(len(record["sequence"]) for record in records),
        "longest_protein": max(len(record["sequence"]) for record in records),
        "proteins_with_X": sum("X" in record["sequence"] for record in records),
        "max_chunk_length": args.max_chunk_length,
        "overlap": args.overlap,
        "chunk_count": len(chunks),
        "chunked_protein_count": sum(count > 1 for count in chunk_counts.values()),
        "sanitized_sha256": sha256_file(args.sanitized),
        "chunked_sha256": sha256_file(args.chunked),
        "chunk_map_sha256": sha256_file(args.chunk_map),
    }, args.summary)
    print(f"Prepared {len(records)} proteins as {len(chunks)} TMbed chunks")


if __name__ == "__main__":
    main()
