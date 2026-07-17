#!/usr/bin/env python3
"""Repair strictly matched HX-308 Stage-1 chemistry without claiming QA gates."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.chemistry_repair import (  # noqa: E402
    build_chemistry_repair,
    read_tsv,
    write_chemistry_repair_bundle,
)
from gsmm.reaction_mapping.resources import load_rhea_records  # noqa: E402


def _read_shards(root: Path, pattern: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    paths = sorted(root.glob(pattern))
    if not paths:
        raise SystemExit(f"No database shards match {root / pattern}")
    for path in paths:
        with path.open(encoding="utf-8", newline="") as handle:
            rows.extend({key: (value or "").strip() for key, value in row.items()} for row in csv.DictReader(handle, delimiter="\t"))
    return rows


def _load_model(path: Path):
    import cobra

    if path.suffix.lower() == ".json":
        return cobra.io.load_json_model(path)
    return cobra.io.read_sbml_model(path)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Generate a repaired full GENRE, a distinct disabled-free simulation "
            "model, and one adjudication row for every disabled reaction."
        )
    )
    parser.add_argument(
        "--model", type=Path,
        default=ROOT / "models/hx308/stage1/iHX308-GEM-v0.1.json",
    )
    parser.add_argument(
        "--template-ledger", type=Path,
        default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv",
    )
    parser.add_argument(
        "--reconstruction-ledger", type=Path,
        default=ROOT / "reports/hx308-stage1-union/full_reconstruction_ledger.tsv",
    )
    parser.add_argument(
        "--modelseed-root", type=Path,
        default=ROOT / "data/external/hx308/reaction-resources/modelseed/v1.1.2",
    )
    parser.add_argument(
        "--rhea-reactions", type=Path,
        default=ROOT / "data/external/hx308/reaction-resources/rhea/141/rhea-reactions.txt.gz",
    )
    parser.add_argument(
        "--rhea2ec", type=Path,
        default=ROOT / "data/external/hx308/reaction-resources/rhea/141/rhea2ec.tsv",
    )
    parser.add_argument("--modelseed-version", default="v1.1.2")
    parser.add_argument("--rhea-version", default="141")
    parser.add_argument(
        "--output-directory", type=Path,
        default=ROOT / "data/processed/hx308/model/stage1_chemistry_repair",
    )
    args = parser.parse_args()
    required = {
        "model": args.model,
        "template_ledger": args.template_ledger,
        "reconstruction_ledger": args.reconstruction_ledger,
        "rhea_reactions": args.rhea_reactions,
        "rhea2ec": args.rhea2ec,
    }
    missing = [key for key, path in required.items() if not path.is_file()]
    if missing:
        raise SystemExit(f"Missing chemistry-repair inputs: {missing}")

    result = build_chemistry_repair(
        _load_model(args.model),
        template_rows=read_tsv(args.template_ledger),
        reconstruction_ledger_rows=read_tsv(args.reconstruction_ledger),
        modelseed_reaction_rows=_read_shards(args.modelseed_root, "reaction_*.tsv"),
        modelseed_compound_rows=_read_shards(args.modelseed_root, "compound_*.tsv"),
        rhea_records=load_rhea_records(args.rhea_reactions),
        rhea2ec_rows=read_tsv(args.rhea2ec),
        modelseed_version=args.modelseed_version,
        rhea_version=args.rhea_version,
        # No validated_reactivation_ids are accepted from this command. Energy,
        # direction and task validation belong to the subsequent QA workflow.
        validated_reactivation_ids=(),
    )
    manifest = write_chemistry_repair_bundle(args.output_directory, result)
    print(json.dumps({**result.summary, "manifest": manifest}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
