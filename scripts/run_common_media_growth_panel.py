#!/usr/bin/env python3
"""Run the reusable cross-microbe culture-media growth panel."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.common_media_panel import run_panel  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config", type=Path, default=Path("config/hx308_common_media_panel.json"),
    )
    parser.add_argument(
        "--output", type=Path, default=Path("reports/hx308-common-media-panel"),
    )
    args = parser.parse_args()
    config = args.config if args.config.is_absolute() else REPO_ROOT / args.config
    output = args.output if args.output.is_absolute() else REPO_ROOT / args.output
    summary = run_panel(config.resolve(), output.resolve(), REPO_ROOT.resolve())
    print(
        f"{summary['model_id']}: {summary['medium_count']} media, "
        f"{summary['prediction_count']} condition variants; {summary['run_status']}"
    )


if __name__ == "__main__":
    main()
