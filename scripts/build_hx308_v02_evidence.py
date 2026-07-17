#!/usr/bin/env python3
"""Build the iHX308 v0.2 evidence, mining, and status bundle."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_evidence import build_evidence_bundle  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=ROOT / "reports/hx308-v02-evidence"
    )
    args = parser.parse_args()
    try:
        manifest = build_evidence_bundle(ROOT, args.output)
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps({
        "status": manifest["qa_status"], "output": str(args.output.resolve()),
        "counts": manifest["counts"],
    }, indent=2, ensure_ascii=False))
    return 0 if manifest["qa_status"].startswith("PASS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
