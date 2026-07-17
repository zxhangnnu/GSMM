#!/usr/bin/env python3
"""Merge consensus and eggNOG KO evidence into the full candidate union."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.annotation.full_ko_evidence import (  # noqa: E402
    merge_full_ko_evidence,
    summarize_full_ko_evidence,
    write_json,
    write_tsv,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--consensus", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_consensus.tsv")
    parser.add_argument("--eggnog-comparison", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv")
    parser.add_argument("--summary", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/full_ko_evidence_summary.json")
    args = parser.parse_args()
    rows = merge_full_ko_evidence(args.consensus, args.eggnog_comparison)
    summary = summarize_full_ko_evidence(rows)
    write_tsv(rows, args.output)
    write_json(summary, args.summary)
    print(f"{summary['genes_with_any_ko']} genes; {summary['gene_ko_pairs']} gene-KO pairs")


if __name__ == "__main__":
    main()
