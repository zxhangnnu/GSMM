#!/usr/bin/env python3
"""Generate conservative media and bind growth plus exact DHA/EPA feasibility tasks."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.media import (  # noqa: E402
    MEDIA_FIELDS, MEDIUM_SOURCE, all_medium_rows, encode_exchange_bounds, write_tsv,
)


TASK_BY_MEDIUM = {
    medium_id: "GROWTH_" + medium_id.replace("HX308_", "HX308_").upper()
    for medium_id in MEDIUM_SOURCE
}

EXACT_PUFA_TARGETS = {
    "DHA_SYNTHESIS": "c226(3)[c]",
    "EPA_SYNTHESIS": "c205(3)[c]",
}
PUFA_TASK_MEDIUM = "HX308_seed_v2"


def bind_tasks(
    bindings: list[dict[str, str]],
    by_medium: dict[str, list[dict[str, str]]],
    *,
    model_scope: str,
    biomass_reaction: str,
) -> set[str]:
    """Bind the four growth tasks and only exact DHA/EPA tasks to mapped media."""
    task_to_medium = {task: medium for medium, task in TASK_BY_MEDIUM.items()}
    task_to_medium.update({task: PUFA_TASK_MEDIUM for task in EXACT_PUFA_TARGETS})
    updated: set[str] = set()
    for binding in bindings:
        if binding["model_scope"] != model_scope or binding["task_id"] not in task_to_medium:
            continue
        medium_id = task_to_medium[binding["task_id"]]
        if binding["task_id"] in EXACT_PUFA_TARGETS:
            product = "DHA" if binding["task_id"] == "DHA_SYNTHESIS" else "EPA"
            binding.update({
                "target_type": "metabolite",
                "target_ids": EXACT_PUFA_TARGETS[binding["task_id"]],
                "condition_bounds": encode_exchange_bounds(by_medium[medium_id]),
                "mapping_status": "ready",
                "notes": (
                    f"Exact cytosolic {product} demand evaluated under the routinely used, already mapped "
                    "HX308_seed_v2 condition using finite conservative bounds from "
                    "config/hx308_stage1_media_exchange_mapping.tsv; positive flux demonstrates pathway "
                    "feasibility, not a quantitative titer or yield prediction."
                ),
            })
        else:
            binding.update({
                "target_type": "reaction",
                "target_ids": biomass_reaction,
                "condition_bounds": encode_exchange_bounds(by_medium[medium_id]),
                "mapping_status": "ready",
                "notes": (
                    "Connectivity smoke only using finite conservative bounds from "
                    "config/hx308_stage1_media_exchange_mapping.tsv; growth is not a quantitative prediction."
                ),
            })
        updated.add(binding["task_id"])
    expected = set(task_to_medium)
    if updated != expected:
        raise RuntimeError(f"Task bindings missing: {sorted(expected - updated)}")
    return updated


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--media-output", type=Path, required=True)
    parser.add_argument("--bindings", type=Path, required=True)
    parser.add_argument("--model-scope", default="iHX308-GEM-v0.1")
    parser.add_argument("--biomass-reaction", default="biomass")
    args = parser.parse_args()

    rows = all_medium_rows()
    write_tsv(rows, args.media_output, MEDIA_FIELDS)
    by_medium = {
        medium_id: [row for row in rows if row["medium_id"] == medium_id]
        for medium_id in MEDIUM_SOURCE
    }
    with args.bindings.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        bindings = list(reader)
    bind_tasks(
        bindings,
        by_medium,
        model_scope=args.model_scope,
        biomass_reaction=args.biomass_reaction,
    )
    write_tsv(bindings, args.bindings, fields)


if __name__ == "__main__":
    main()
