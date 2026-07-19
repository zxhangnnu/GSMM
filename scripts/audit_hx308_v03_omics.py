#!/usr/bin/env python3
"""Freeze and audit HX-308 v0.3 wild-type 48 h omics inputs."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.intake.v03_omics import build_intake  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--scope", type=Path,
        default=REPO_ROOT / "config/hx308_v03_omics_scope.json",
    )
    parser.add_argument(
        "--raw-root", type=Path,
        default=REPO_ROOT / "data/raw/hx308/intake",
    )
    parser.add_argument(
        "--processed-root", type=Path,
        default=REPO_ROOT / "data/processed/hx308/v03/omics",
    )
    parser.add_argument(
        "--report-root", type=Path,
        default=REPO_ROOT / "reports/hx308-v03-omics-intake",
    )
    parser.add_argument(
        "--config-root", type=Path,
        default=REPO_ROOT / "config",
    )
    args = parser.parse_args()
    summary = build_intake(
        args.scope, args.raw_root, args.processed_root, args.report_root,
        args.config_root,
    )
    print(f"scope_gate={summary['scope_gate']['derivative_column_gate']}")
    print(f"model_integration_gate={summary['model_integration_gate']}")


if __name__ == "__main__":
    main()
