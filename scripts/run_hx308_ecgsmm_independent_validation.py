#!/usr/bin/env python3
"""Evaluate eciHX308 metabolic tasks against independent HX-308 literature."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.enzyme.validation import (  # noqa: E402
    evaluate_independent_evidence,
    validation_summary,
)
from gsmm.qa.tasks import read_tsv, sha256_file  # noqa: E402


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", required=True)
    parser.add_argument("--registry", required=True)
    parser.add_argument("--tasks", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    model_path = Path(args.model)
    registry_path = Path(args.registry)
    tasks_path = Path(args.tasks)
    results = evaluate_independent_evidence(
        read_tsv(registry_path), read_tsv(tasks_path)
    )
    summary = validation_summary(results)
    summary.update(
        {
            "model_sha256": sha256_file(model_path),
            "registry_sha256": sha256_file(registry_path),
            "metabolic_tasks_sha256": sha256_file(tasks_path),
        }
    )
    output_dir = Path(args.output_dir)
    write_tsv(output_dir / "independent_validation.tsv", results)
    (output_dir / "independent_validation_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, sort_keys=True))
    return 0 if summary["verdict"].startswith("PASS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
