#!/usr/bin/env python3
"""Build iHX308 v0.2-balance-repaired without deleting reactions."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.model_build.v02_balance_repair import (  # noqa: E402
    build_v02_balance_repaired,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-model", type=Path, required=True)
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=REPO_ROOT / "data/processed/hx308/v0.2-balance-repaired",
    )
    args = parser.parse_args()
    manifest = build_v02_balance_repaired(
        args.source_model,
        args.output_directory,
    )
    counts = manifest["output_model"]["counts"]
    print(
        "BUILT_V02_BALANCE_REPAIRED: "
        f"{counts['reactions']} reactions, "
        f"{counts['metabolites']} metabolites, "
        f"{counts['genes']} genes; "
        f"default objective={manifest['output_model']['default_objective_flux']:.12g}"
    )


if __name__ == "__main__":
    main()
