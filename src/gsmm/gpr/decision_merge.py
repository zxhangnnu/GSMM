"""Merge non-lipid decisions and lipid overrides without hiding conflicts."""

from __future__ import annotations

import csv
from pathlib import Path

from gsmm.model_build.stage1 import DECISION_FIELDS, OVERRIDE_FIELDS


MERGED_FIELDS = (
    "record_type", "record_id", "reaction_id", "gpr", "acceptance_state",
    "evidence_grade", "decision_source", "evidence_refs", "curator", "notes",
)


def _read(path: Path, expected: tuple[str, ...]) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != list(expected):
            raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
        return list(reader)


def merge_accepted_decisions(
    decisions_path: Path,
    lipid_overrides_path: Path,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for row in _read(decisions_path, DECISION_FIELDS):
        if row["acceptance_state"] != "accepted":
            continue
        rows.append({
            "record_type": "non_lipid_decision",
            "record_id": row["decision_id"],
            "reaction_id": row["reaction_id"],
            "gpr": row["proposed_gpr"],
            "acceptance_state": row["acceptance_state"],
            "evidence_grade": row["evidence_grade"],
            "decision_source": row["decision_source"],
            "evidence_refs": row["evidence_refs"],
            "curator": row["curator"],
            "notes": row["notes"],
        })
    for row in _read(lipid_overrides_path, OVERRIDE_FIELDS):
        if row["acceptance_state"] != "accepted":
            continue
        rows.append({
            "record_type": "lipid_override",
            "record_id": row["override_id"],
            "reaction_id": row["reaction_id"],
            "gpr": row["accepted_gpr"],
            "acceptance_state": row["acceptance_state"],
            "evidence_grade": row["evidence_grade"],
            "decision_source": f"manual_lipid_override:{row['override_type']}",
            "evidence_refs": row["evidence_refs"],
            "curator": row["curator"],
            "notes": row["notes"],
        })
    by_reaction: dict[str, dict[str, str]] = {}
    for row in rows:
        reaction = row["reaction_id"]
        if not reaction:
            raise ValueError(f"Accepted row lacks reaction_id: {row['record_id']}")
        if reaction in by_reaction:
            prior = by_reaction[reaction]
            raise ValueError(
                f"Accepted decision collision for {reaction}: {prior['record_id']} versus {row['record_id']}"
            )
        if not row["gpr"] or not row["curator"] or not row["evidence_refs"]:
            raise ValueError(f"Incomplete accepted row: {row['record_id']}")
        by_reaction[reaction] = row
    return sorted(rows, key=lambda row: (row["reaction_id"], row["record_type"]))
