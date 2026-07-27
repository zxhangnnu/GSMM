#!/usr/bin/env python3
"""Build the conservative v0.5new sugar-phenotype-gated model."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.phenotype_gating import (  # noqa: E402
    build_phenotype_gated_model,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input-model",
        type=Path,
        default=(
            ROOT / "data/processed/hx308/hondaea-orthology-v0.1/"
            "iHX308-GEM-v0.4new-hondaea-evidence.xml"
        ),
    )
    parser.add_argument(
        "--gate-config",
        type=Path,
        default=ROOT / "config/hx308_sugar_phenotype_gates.tsv",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=ROOT / "data/processed/hx308/v0.5new-phenotype-gated",
    )
    args = parser.parse_args()
    manifest = build_phenotype_gated_model(
        args.input_model, args.gate_config, args.output_directory
    )
    print(json.dumps(manifest["output_model"], ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
