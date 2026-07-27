#!/usr/bin/env python3
"""Run the conservative HX-308 monosaccharide growth screen."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.qa.sugar_growth import (  # noqa: E402
    run_sugar_growth_screen,
    write_sugar_growth_outputs,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument(
        "--gate-config",
        type=Path,
        default=ROOT / "config/hx308_sugar_phenotype_gates.tsv",
    )
    parser.add_argument(
        "--bindings",
        type=Path,
        default=ROOT / "config/hx308_v02_task_bindings.tsv",
    )
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()
    rows, summary = run_sugar_growth_screen(
        args.model, args.gate_config, args.bindings
    )
    write_sugar_growth_outputs(rows, summary, args.output_tsv, args.output_json)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
