#!/usr/bin/env python3
"""Validate the canonical provisional iHX308 ecGSMM bundle."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.enzyme.validation import validate_bundle, write_validation  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--base-model",
        default=ROOT / "models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml",
    )
    parser.add_argument(
        "--ec-model",
        default=ROOT / "models/hx308/ecgsmm/v0.4-provisional/eciHX308-v0.4-provisional.xml",
    )
    parser.add_argument(
        "--report-dir", default=ROOT / "reports/hx308-ecgsmm-v04-provisional"
    )
    parser.add_argument("--config", default=ROOT / "config/hx308_ecgsmm_v04.json")
    args = parser.parse_args()
    report_dir = Path(args.report_dir)
    with (report_dir / "base_to_ec_reaction_crosswalk.tsv").open(
        encoding="utf-8", newline=""
    ) as handle:
        crosswalk = list(csv.DictReader(handle, delimiter="\t"))
    config = json.loads(Path(args.config).read_text(encoding="utf-8"))
    bounds = {
        name: float(values["effective_pool_g_per_gdw"])
        for name, values in config["protein_pool_scenarios"].items()
    }
    report = validate_bundle(
        base_model_path=args.base_model,
        ec_model_path=args.ec_model,
        crosswalk_rows=crosswalk,
        pool_bounds=bounds,
    )
    write_validation(report_dir / "validation_summary.json", report)
    print(report["status"])
    return 0 if report["status"] == "PASS_WITH_DECLARED_GAPS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
