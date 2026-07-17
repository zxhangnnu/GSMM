#!/usr/bin/env python3
"""Map normalized HX-308 KO evidence to KEGG objects."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.kegg_mapping import (  # noqa: E402
    map_gene_kos,
    read_gene_ko_rows,
    read_links,
    read_names,
    summarize_mappings,
    write_summary,
    write_tsv,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--kegg-dir", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--output-summary", type=Path, required=True)
    args = parser.parse_args()
    rows = map_gene_kos(
        read_gene_ko_rows(args.evidence),
        read_links(args.kegg_dir / "link__reaction__ko.tsv"),
        read_links(args.kegg_dir / "link__enzyme__ko.tsv"),
        read_links(args.kegg_dir / "link__module__ko.tsv"),
        read_links(args.kegg_dir / "link__pathway__ko.tsv", target_prefix="path:map"),
        read_names(args.kegg_dir / "list__reaction.tsv"),
        read_names(args.kegg_dir / "list__module.tsv"),
        read_names(args.kegg_dir / "list__pathway.tsv"),
    )
    summary = summarize_mappings(rows)
    write_tsv(rows, args.output_tsv)
    write_summary(summary, args.output_summary)
    print(f"genes with KO: {summary['genes_with_ko']}")
    print(f"genes with KEGG reaction link: {summary['genes_with_reaction_link']}")
    print(f"unique KEGG reactions: {summary['unique_reaction_ids']}")


if __name__ == "__main__":
    main()
