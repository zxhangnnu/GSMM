#!/usr/bin/env python3
"""Fetch, freeze and quality-audit iHX308 v0.2 reference models."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_references import build_reference_library  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "reports/hx308-v02-reference-models",
        help="Tracked report bundle output directory under the repository reports/ tree",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Require all raw artifacts to exist locally; do not access the network",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        manifest = build_reference_library(
            ROOT,
            args.output.resolve(),
            fetch=not args.offline,
        )
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps({
        "status": manifest["qa_status"],
        "output": str(args.output.resolve()),
        "counts": manifest["counts"],
    }, ensure_ascii=False, indent=2))
    return 0 if manifest["qa_status"].startswith("PASS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
