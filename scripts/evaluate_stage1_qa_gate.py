#!/usr/bin/env python3
"""Combine Stage 1 structural, MEMOTE and metabolic-task evidence."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.gate import evaluate_stage1_gate  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--sbml-json", type=Path, required=True)
    parser.add_argument("--memote-metadata", type=Path, required=True)
    parser.add_argument("--memote-scorecard", type=Path, required=True)
    parser.add_argument("--task-summary", type=Path, required=True)
    parser.add_argument(
        "--waivers", type=Path,
        default=REPO_ROOT / "config/hx308_stage1_memote_waivers.tsv",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = evaluate_stage1_gate(
        args.model, args.sbml_json, args.memote_metadata,
        args.memote_scorecard, args.task_summary, args.waivers,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Stage 1 QA gate: {result['overall_gate']}")
    raise SystemExit({"PASS": 0, "INCOMPLETE": 2, "FAIL": 1}[result["overall_gate"]])


if __name__ == "__main__":
    main()
