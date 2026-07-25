#!/usr/bin/env python3
"""Build iHX308 v0.3new as a non-decreasing evidence augmentation."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.model_build.monotonic_augmentation import (  # noqa: E402
    build_monotonic_augmentation,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--core-model", type=Path, required=True)
    parser.add_argument("--reference-model", type=Path, required=True)
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=REPO_ROOT / "data/processed/hx308/v0.3new-monotonic",
    )
    args = parser.parse_args()
    manifest = build_monotonic_augmentation(
        args.core_model,
        args.reference_model,
        args.output_directory,
    )
    simulation = manifest["simulation_qualified"]
    evidence = manifest["evidence_review"]
    print(
        "BUILT_V03NEW_MONOTONIC: "
        f"simulation={simulation['counts']}; "
        f"evidence={evidence['counts']}; "
        f"objective={simulation['default_objective_flux']:.12g}"
    )


if __name__ == "__main__":
    main()
