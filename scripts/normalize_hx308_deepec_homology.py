#!/usr/bin/env python3
"""Normalize the official DeepECtransformer DIAMOND fallback results."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hits", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    with args.hits.open(encoding="utf-8") as handle:
        for line in handle:
            (
                gene, subject, evalue, bitscore, query_length, subject_length,
                alignment_length, pident, query_coverage,
            ) = line.rstrip("\n").split("\t")
            ecs = re.search(r"\|EC:(.+)$", subject)
            if not ecs:
                continue
            for ec in ecs.group(1).split(";"):
                rows.append({
                    "sequence_name": gene,
                    "predicted_label": f"EC:{ec}",
                    "confidence": f"{float(pident) / 100:.6f}",
                    "label_description": (
                        "DeepECtransformer_official_SwissProt_enzyme_DIAMOND_"
                        f"fallback;subject={subject};identity={pident};"
                        f"query_coverage={query_coverage};evalue={evalue};"
                        f"bitscore={bitscore};alignment_length={alignment_length};"
                        f"query_length={query_length};subject_length={subject_length}"
                    ),
                })
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=(
                "sequence_name", "predicted_label", "confidence",
                "label_description",
            ),
            delimiter="\t", lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
