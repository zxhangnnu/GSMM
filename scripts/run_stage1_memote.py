#!/usr/bin/env python3
"""Run MEMOTE 0.17.0 and freeze HTML/JSON/scorecard provenance."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.memote import run_memote_snapshot  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model", type=Path,
        default=REPO_ROOT / "data/processed/hx308/model/stage1_multireference_union/iHX308_GEM_v0_1_simulation_ready_draft.xml",
    )
    parser.add_argument(
        "--output-directory", type=Path,
        default=REPO_ROOT / "reports/hx308-stage1-qa/comprehensive-simulation-ready/memote",
    )
    parser.add_argument("--memote", type=Path, default=REPO_ROOT / ".venv/modeling/bin/memote")
    parser.add_argument("--solver", default="glpk")
    parser.add_argument("--solver-timeout", type=int, default=10)
    parser.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()
    metadata = run_memote_snapshot(
        args.model,
        args.output_directory,
        memote_executable=args.memote,
        solver=args.solver,
        solver_timeout=args.solver_timeout,
        baseline_only=args.baseline_only,
    )
    print(
        f"MEMOTE complete: exit={metadata['exit_code']}, "
        f"score={metadata['memote_total_score']:.4f}, sha256={metadata['model_sha256']}"
    )


if __name__ == "__main__":
    main()
