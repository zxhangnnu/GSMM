#!/usr/bin/env python3
"""Create structured HX-308 annotation evidence for draft reconstruction."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.evidence import (  # noqa: E402
    normalize_row,
    read_annotation_rows,
    summarize,
    write_summary,
    write_tsv,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--annotation-table", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--output-summary", type=Path, required=True)
    parser.add_argument("--exclude-gene", action="append", default=[])
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    rows = [
        normalize_row(row, set(args.exclude_gene))
        for row in read_annotation_rows(args.annotation_table)
    ]
    summary = summarize(rows)
    write_tsv(rows, args.output_tsv)
    write_summary(summary, args.output_summary)
    print(f"genes: {summary['gene_count']}")
    print(f"genes with KO: {summary['genes_with_ko']}")
    print(f"evidence tiers: {summary['evidence_tiers']}")


if __name__ == "__main__":
    main()
