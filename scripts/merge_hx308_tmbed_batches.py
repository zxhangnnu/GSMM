#!/usr/bin/env python3
"""Merge TMbed batch outputs in original chunk order with full coverage checks."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.localization import merge_tmbed_batch_outputs, read_fasta  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--original", type=Path, required=True)
    parser.add_argument("--batch-output", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records = read_fasta(args.original)
    merge_tmbed_batch_outputs(records, args.batch_output, args.output)
    print(f"Merged {len(args.batch_output)} TMbed batches covering {len(records)} chunks")


if __name__ == "__main__":
    main()
