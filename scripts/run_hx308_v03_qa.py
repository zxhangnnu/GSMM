#!/usr/bin/env python3
"""Run metabolic-task and energy-cycle checks on the HX-308 v0.3 candidate."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.qa.v03_model_qa import run_v03_model_qa  # noqa: E402
from gsmm.model_build.v03_omics import refresh_v03_manifest_qa_artifacts  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model-directory",
        type=Path,
        default=ROOT / "models/hx308/stage1/v0.3",
    )
    parser.add_argument(
        "--report-directory",
        type=Path,
        default=ROOT / "reports/hx308-v03-model-qa",
    )
    args = parser.parse_args()
    result = run_v03_model_qa(ROOT, args.model_directory, args.report_directory)
    refresh_v03_manifest_qa_artifacts(args.model_directory, args.report_directory)
    print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    return 0 if result["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
