#!/usr/bin/env python3
"""Audit the project-owner supplied HX-308 genome/annotation input set."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.intake.genome_audit import (  # noqa: E402
    audit_genome_inputs,
    write_anomalies,
    write_json,
    write_manifest,
    write_markdown,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--gff", type=Path, required=True)
    parser.add_argument("--cds", type=Path, required=True)
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--annotation-table", type=Path, required=True)
    parser.add_argument("--strain", default="Schizochytrium sp. HX-308")
    parser.add_argument("--sequencing-generation", default="second_generation_short_read")
    parser.add_argument("--access-date", required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-markdown", type=Path, required=True)
    parser.add_argument("--output-manifest", type=Path, required=True)
    parser.add_argument("--output-anomalies", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    result = audit_genome_inputs(
        args.genome,
        args.gff,
        args.cds,
        args.protein,
        args.annotation_table,
        strain=args.strain,
        sequencing_generation=args.sequencing_generation,
        access_date=args.access_date,
    )
    write_json(result, args.output_json)
    write_markdown(result, args.output_markdown)
    write_manifest(result, args.output_manifest)
    write_anomalies(result, args.output_anomalies)
    print(f"v0.1 draft input gate: {result['gate']['v0_1_draft_input']}")
    print(f"translation match: {result['cross_file_consistency']['translation_match_percent']:.4f}%")


if __name__ == "__main__":
    main()
