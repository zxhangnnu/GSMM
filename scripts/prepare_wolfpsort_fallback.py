#!/usr/bin/env python3
"""Prepare non-overlapping fallback chunks for proteins omitted by WoLF PSORT."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.localization import (  # noqa: E402
    parse_wolfpsort,
    read_fasta,
    write_wolf_fallback_chunks,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--wolf-output", type=Path, required=True)
    parser.add_argument("--chunk-fasta", type=Path, required=True)
    parser.add_argument("--chunk-map", type=Path, required=True)
    parser.add_argument("--max-chunk-length", type=int, default=4000)
    args = parser.parse_args()

    records = read_fasta(args.protein)
    predicted = parse_wolfpsort(args.wolf_output)
    missing = {record["gene_id"] for record in records} - set(predicted)
    rows = write_wolf_fallback_chunks(
        records,
        missing,
        args.chunk_fasta,
        args.chunk_map,
        max_chunk_length=args.max_chunk_length,
    )
    print(f"Prepared {len(rows)} fallback chunks for {len(missing)} proteins: {','.join(sorted(missing))}")


if __name__ == "__main__":
    main()
