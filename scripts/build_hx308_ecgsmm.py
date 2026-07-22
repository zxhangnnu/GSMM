#!/usr/bin/env python3
"""Build the provisional iHX308 enzyme-constrained model bundle."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.enzyme.pipeline import build_bundle  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=ROOT / "config/hx308_ecgsmm_v04.json")
    parser.add_argument(
        "--base-model",
        default=ROOT / "models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml",
    )
    parser.add_argument("--protein-fasta", required=True)
    parser.add_argument("--brenda", required=True)
    parser.add_argument("--ml-consensus")
    parser.add_argument("--readiness", action="append", required=True)
    parser.add_argument(
        "--framework-registry",
        default=ROOT / "config/hx308_ec_framework_registry.tsv",
    )
    parser.add_argument(
        "--output-model",
        default=ROOT / "models/hx308/ecgsmm/v0.4-provisional/eciHX308-v0.4-provisional.xml",
    )
    parser.add_argument(
        "--report-dir", default=ROOT / "reports/hx308-ecgsmm-v04-provisional"
    )
    args = parser.parse_args()
    manifest = build_bundle(
        config_path=args.config,
        base_model_path=args.base_model,
        protein_fasta_path=args.protein_fasta,
        brenda_path=args.brenda,
        readiness_paths=args.readiness,
        framework_registry_path=args.framework_registry,
        ml_consensus_path=args.ml_consensus,
        output_model_path=args.output_model,
        report_dir=args.report_dir,
    )
    print(manifest["status"])
    print(manifest["output"]["path"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
