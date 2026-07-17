#!/usr/bin/env python3
"""Run model-hash-bound MEMOTE snapshots for all iHX308 v0.2 layers."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_models import LAYER_FILES  # noqa: E402
from gsmm.qa.memote import run_memote_snapshot  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model-directory",
        type=Path,
        default=ROOT / "models/hx308/stage1/v0.2",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=ROOT / "reports/hx308-v02-model-qa/memote",
    )
    parser.add_argument(
        "--memote",
        type=Path,
        default=ROOT / ".venv/modeling/bin/memote",
    )
    parser.add_argument("--solver", default="glpk")
    parser.add_argument("--solver-timeout", type=int, default=10)
    parser.add_argument(
        "--layers",
        nargs="+",
        choices=tuple(LAYER_FILES),
        default=list(LAYER_FILES),
    )
    args = parser.parse_args()
    results: dict[str, object] = {}
    for layer in args.layers:
        metadata = run_memote_snapshot(
            args.model_directory / LAYER_FILES[layer],
            args.output_directory / layer,
            memote_executable=args.memote,
            solver=args.solver,
            solver_timeout=args.solver_timeout,
            baseline_only=False,
        )
        results[layer] = {
            "exit_code": metadata["exit_code"],
            "model_sha256": metadata["model_sha256"],
            "memote_total_score": metadata["memote_total_score"],
        }
    print(json.dumps(results, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
