#!/usr/bin/env python3
"""Build the evidence-gated iHX308 v0.2 three-layer technical freeze."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_models import build_v02_models  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model-output",
        type=Path,
        default=ROOT / "models/hx308/stage1/v0.2",
    )
    parser.add_argument(
        "--report-output",
        type=Path,
        default=ROOT / "reports/hx308-v02-model-qa",
    )
    args = parser.parse_args()
    try:
        manifest = build_v02_models(ROOT, args.model_output, args.report_output)
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps({
        "technical_build_status": manifest["technical_build_status"],
        "release_status": manifest["release_status"],
        "model_output": str(args.model_output.resolve()),
        "report_output": str(args.report_output.resolve()),
        "counts": manifest["counts"],
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
