#!/usr/bin/env python3
"""Build the iHX308 v0.2 lipid/terpenoid blueprint and chemical crosswalk."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_blueprint import build_blueprint_bundle  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path,
        default=ROOT / "reports/hx308-v02-blueprint-crosswalk",
    )
    args = parser.parse_args()
    try:
        manifest = build_blueprint_bundle(ROOT, args.output.resolve())
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps({
        "status": manifest["qa_status"],
        "output": str(args.output.resolve()),
        "counts": manifest["counts"],
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
