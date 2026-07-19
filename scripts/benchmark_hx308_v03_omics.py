#!/usr/bin/env python3
"""Build or compare the HX-308 v0.3 omics benchmark."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.v03_omics_benchmark import (  # noqa: E402
    build_v02_baseline,
    build_v03_comparison,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config", type=Path,
        default=REPO_ROOT / "config/hx308_v03_benchmark.json",
    )
    parser.add_argument(
        "--candidate", action="store_true",
        help="Compare the current v0.3 candidate against the frozen v0.2 baseline",
    )
    args = parser.parse_args()
    if args.candidate:
        comparison = build_v03_comparison(args.config, REPO_ROOT)
        layer = comparison["layers"]["simulation_ready"]
        print(
            "v03_simulation_ready_exact_identity_coverage="
            f"{layer['matched_compounds']}/{layer['candidate_compounds']}"
        )
        print(f"v03_memote={layer['memote_total_score']:.12f}")
        print(f"comparison_status={comparison['comparison_status']}")
        return 0 if comparison["comparison_status"] == "PASS" else 2
    baseline = build_v02_baseline(args.config, REPO_ROOT)
    layer = baseline["layers"]["simulation_ready"]
    print(
        "simulation_ready_exact_identity_coverage="
        f"{layer['matched_compounds']}/{layer['candidate_compounds']}"
    )
    print(
        "minimum_v03_memote="
        f"{baseline['v03_acceptance_thresholds']['minimum_simulation_ready_memote_total_score']:.12f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
