#!/usr/bin/env python3
"""Run the reviewed namespace-aware energy-cycle screen on an HX-308 ecModel."""

from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cobra.io import read_sbml_model  # noqa: E402
from gsmm.model_build.v02_models import _energy_cycle_qa  # noqa: E402


def file_sha256(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", required=True)
    parser.add_argument("--crosswalk", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    crosswalk_path = Path(args.crosswalk)
    with crosswalk_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    internal_pseudo_boundaries = sorted(
        {row["capacity_reaction_id"] for row in rows} | {"prot_pool_exchange"}
    )
    report = _energy_cycle_qa(
        {"ec_model": read_sbml_model(args.model)},
        open_boundary_ids=internal_pseudo_boundaries,
    )
    report["ec_internal_pseudo_boundary_count"] = len(internal_pseudo_boundaries)
    report["ec_internal_pseudo_boundary_registry"] = {
        "path": str(crosswalk_path),
        "sha256": file_sha256(crosswalk_path),
    }
    report["ec_internal_pseudo_boundary_policy"] = (
        "Capacity arms and the protein-pool supply are internal coupling constructs, "
        "not environmental nutrients; they remain open while every other COBRA "
        "boundary is closed."
    )
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(report["status"])
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
