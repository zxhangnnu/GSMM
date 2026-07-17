#!/usr/bin/env python3
"""Create the four-column seed table accepted by eggNOG-mapper no-search mode."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.orthology import select_best_diamond_seed_hits  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hits", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = select_best_diamond_seed_hits(args.hits)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=("query", "seed_ortholog", "evalue", "score"),
            delimiter="\t", lineterminator="\n",
        )
        writer.writerows(rows)


if __name__ == "__main__":
    main()
