#!/usr/bin/env python3
"""Run model-bound negative controls and schema-v2 metabolic tasks."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.tasks import run_stage1_tasks, write_task_outputs  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--model-scope", required=True)
    parser.add_argument(
        "--definitions", type=Path,
        default=REPO_ROOT / "config/hx308_stage1_metabolic_tasks.tsv",
    )
    parser.add_argument(
        "--bindings", type=Path,
        default=REPO_ROOT / "config/hx308_stage1_task_bindings.tsv",
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    rows, summary = run_stage1_tasks(
        args.model,
        args.definitions,
        args.bindings,
        model_scope=args.model_scope,
    )
    write_task_outputs(rows, summary, args.output, args.summary)
    print(f"{len(rows)} tasks; required gate={summary['required_task_gate']}")
    raise SystemExit(0 if summary["required_task_gate"] == "PASS" else 2)


if __name__ == "__main__":
    main()
