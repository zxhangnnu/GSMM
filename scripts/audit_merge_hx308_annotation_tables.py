#!/usr/bin/env python3
"""Audit the enhanced HX-308 annotation table and merge KO evidence."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.enhanced_table import (  # noqa: E402
    audit_and_merge,
    read_enhanced_table,
    read_gff_transcripts,
    read_normalized_supplier_kos,
    write_summary,
    write_tsv,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--enhanced-table", type=Path, required=True)
    parser.add_argument("--legacy-evidence", type=Path, required=True)
    parser.add_argument("--gff", type=Path, required=True)
    parser.add_argument("--output-pairs", type=Path, required=True)
    parser.add_argument("--output-summary", type=Path, required=True)
    args = parser.parse_args()
    legacy_kos, excluded = read_normalized_supplier_kos(args.legacy_evidence)
    rows, summary = audit_and_merge(
        read_enhanced_table(args.enhanced_table),
        read_gff_transcripts(args.gff),
        legacy_kos,
        excluded,
    )
    write_tsv(rows, args.output_pairs)
    write_summary(summary, args.output_summary)
    print(f"enhanced genes with KO: {summary['enhanced_genes_with_ko']}")
    print(f"merged genes with KO: {summary['merged_genes_with_ko']}")
    print(f"merged unique KOs: {summary['merged_unique_ko_ids']}")


if __name__ == "__main__":
    main()
