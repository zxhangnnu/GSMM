#!/usr/bin/env python3
"""Translate v0.2 simulation-ready task bindings to eciHX308 capacity arms."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.enzyme.tasks import translate_task_bindings  # noqa: E402


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bindings", default=ROOT / "config/hx308_v02_task_bindings.tsv")
    parser.add_argument("--crosswalk", required=True)
    parser.add_argument(
        "--source-scope", default="v02_template"
    )
    parser.add_argument("--target-scope", required=True)
    parser.add_argument("--fixed-exchange-uptake-rate", type=float)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    rows = translate_task_bindings(
        read_rows(Path(args.bindings)),
        read_rows(Path(args.crosswalk)),
        source_scope=args.source_scope,
        target_scope=args.target_scope,
        fixed_exchange_uptake_rate=args.fixed_exchange_uptake_rate,
    )
    if not rows:
        raise RuntimeError(f"No bindings found for source scope {args.source_scope}")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Translated {len(rows)} bindings")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
