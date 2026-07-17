#!/usr/bin/env python3
"""Merge HX-308 supplier and full-proteome KOfam KO evidence."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.ko_consensus import (  # noqa: E402
    merge_evidence,
    read_kofam_pairs,
    read_supplier_pairs,
    summarize,
    write_summary,
    write_tsv,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--supplier-pairs", type=Path, required=True)
    parser.add_argument("--kofam-pairs", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--output-summary", type=Path, required=True)
    args = parser.parse_args()
    supplier, excluded = read_supplier_pairs(args.supplier_pairs)
    rows = merge_evidence(supplier, read_kofam_pairs(args.kofam_pairs), excluded)
    summary = summarize(rows)
    write_tsv(rows, args.output_tsv)
    write_summary(summary, args.output_summary)
    print(f"genes with any KO: {summary['genes_with_any_ko']}")
    print(f"unique KO IDs: {summary['unique_ko_ids']}")


if __name__ == "__main__":
    main()
