#!/usr/bin/env python3
"""Publish the paired v0.2 versus v0.2-balance-repaired comparison."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.model_build.v02_balance_repair import (  # noqa: E402
    write_comparison_report,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-model", type=Path, required=True)
    parser.add_argument("--repaired-root", type=Path, required=True)
    parser.add_argument("--source-qa-root", type=Path, required=True)
    parser.add_argument(
        "--report-directory",
        type=Path,
        default=REPO_ROOT / "reports/hx308-v02-balance-repaired",
    )
    args = parser.parse_args()
    manifest = write_comparison_report(
        source_model=args.source_model,
        repaired_root=args.repaired_root,
        source_qa_root=args.source_qa_root,
        report_directory=args.report_directory,
    )
    print(manifest["status"])


if __name__ == "__main__":
    main()
