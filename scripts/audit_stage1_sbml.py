#!/usr/bin/env python3
"""Run strict libSBML/COBRApy Stage 1 round-trip checks."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.sbml import audit_sbml_fbc_roundtrip, write_json  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()
    result = audit_sbml_fbc_roundtrip(args.model, baseline_only=args.baseline_only)
    write_json(result, args.output)
    print(f"{args.model}: {result['status']} ({result['model_sha256']})")
    raise SystemExit(0 if result["status"] == "PASS" else 1)


if __name__ == "__main__":
    main()
