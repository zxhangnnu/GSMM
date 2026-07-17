#!/usr/bin/env python3
"""Build the immutable v0.1 reaction/QA/input baseline for iHX308 v0.2."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_baseline import build_bundle  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "reports/hx308-v02-baseline",
        help="Output directory (default: reports/hx308-v02-baseline)",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    manifest = build_bundle(ROOT, args.output.resolve())
    print(json.dumps({
        "status": manifest["qa_status"],
        "output": str(args.output.resolve()),
        "counts": manifest["counts"],
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
