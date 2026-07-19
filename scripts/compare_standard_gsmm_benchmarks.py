#!/usr/bin/env python3
"""Build a deterministic cross-model table from standard benchmark summaries."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.standard_benchmark import write_comparison  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    paths = [path if path.is_absolute() else REPO_ROOT / path for path in args.summary]
    summaries = [json.loads(path.read_text(encoding="utf-8")) for path in paths]
    output = args.output if args.output.is_absolute() else REPO_ROOT / args.output
    write_comparison(summaries, output)
    print(f"Wrote {len(summaries)} benchmark rows to {output}")


if __name__ == "__main__":
    main()
