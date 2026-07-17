#!/usr/bin/env python3
"""Build the iHX308 v0.2 localization status and consensus bundle."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_localization import build_localization_bundle  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "reports/hx308-v02-localization",
        help="Tracked bundle directory under the repository reports/ tree",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        manifest = build_localization_bundle(ROOT, args.output)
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
