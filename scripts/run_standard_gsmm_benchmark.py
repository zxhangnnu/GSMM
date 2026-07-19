#!/usr/bin/env python3
"""Run the repository-standard post-build GSMM benchmark."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.standard_benchmark import run_benchmark  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = args.config if args.config.is_absolute() else REPO_ROOT / args.config
    output = args.output if args.output.is_absolute() else REPO_ROOT / args.output
    summary = run_benchmark(config.resolve(), output.resolve(), REPO_ROOT.resolve())
    print(
        f"{summary['model_id']}: {summary['run_status']}; "
        f"hard failures={len(summary['hard_failure_check_ids'])}"
    )
    raise SystemExit(0 if summary["run_status"] != "FAIL" else 2)


if __name__ == "__main__":
    main()
