import csv

import pytest

from gsmm.gpr.decision_merge import merge_accepted_decisions
from gsmm.model_build.stage1 import DECISION_FIELDS, OVERRIDE_FIELDS


def write(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def decision(reaction="R1"):
    return {
        "decision_id": "D1", "reaction_id": reaction, "proposed_gpr": "A1",
        "acceptance_state": "accepted", "evidence_grade": "B_supported",
        "decision_source": "strict", "evidence_refs": "ref", "curator": "curator", "notes": "",
    }


def override(reaction="R2", state="accepted"):
    return {
        "override_id": "L1", "reaction_id": reaction, "accepted_gpr": "A2",
        "acceptance_state": state, "evidence_grade": "B_supported",
        "override_type": "lipid", "traceable_alias_ids": "", "evidence_refs": "ref",
        "curator": "curator" if state == "accepted" else "", "notes": "",
    }


def test_merge_keeps_only_accepted_and_separate_sources(tmp_path):
    d, o = tmp_path / "d.tsv", tmp_path / "o.tsv"
    write(d, DECISION_FIELDS, [decision()])
    write(o, OVERRIDE_FIELDS, [override(), override("R3", "unresolved")])
    rows = merge_accepted_decisions(d, o)
    assert [(row["reaction_id"], row["record_type"]) for row in rows] == [
        ("R1", "non_lipid_decision"), ("R2", "lipid_override")
    ]


def test_merge_refuses_reaction_collision(tmp_path):
    d, o = tmp_path / "d.tsv", tmp_path / "o.tsv"
    write(d, DECISION_FIELDS, [decision("R1")])
    write(o, OVERRIDE_FIELDS, [override("R1")])
    with pytest.raises(ValueError, match="collision"):
        merge_accepted_decisions(d, o)
