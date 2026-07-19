#!/usr/bin/env python3
"""Freeze the v0.2 comparator used by the HX-308 v0.3 omics loop."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.v03_omics_benchmark import build_v02_baseline  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config", type=Path,
        default=REPO_ROOT / "config/hx308_v03_benchmark.json",
    )
    args = parser.parse_args()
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


if __name__ == "__main__":
    main()
