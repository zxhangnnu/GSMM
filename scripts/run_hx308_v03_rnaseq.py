#!/usr/bin/env python3
"""Run WT 48 h HX-308 RNA-seq QC and decoy-aware Salmon quantification."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.intake.v03_rnaseq import run_v03_rnaseq  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--intake-root",
        type=Path,
        required=True,
        help="Read-only HX-308 intake directory containing 01/02/03 inputs",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=ROOT / "data/processed/hx308/v03/omics/transcriptome",
    )
    parser.add_argument(
        "--report-directory",
        type=Path,
        default=ROOT / "reports/hx308-v03-rnaseq-qc",
    )
    parser.add_argument(
        "--tool-prefix",
        type=Path,
        default=Path("/data/p232701007/tool-envs/gsmm-rnaseq-v03"),
    )
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--skip-checksums", action="store_true")
    args = parser.parse_args()
    try:
        summary = run_v03_rnaseq(
            repo_root=ROOT,
            intake_root=args.intake_root.resolve(),
            output_dir=args.output_directory.resolve(),
            report_dir=args.report_directory.resolve(),
            tool_prefix=args.tool_prefix.resolve(),
            threads=args.threads,
            verify_checksums=not args.skip_checksums,
        )
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True))
    return 0 if str(summary["status"]).startswith("PASS") else 3


if __name__ == "__main__":
    raise SystemExit(main())
