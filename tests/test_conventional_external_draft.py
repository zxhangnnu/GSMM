from __future__ import annotations

import csv
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.conventional_external_draft import infer_gpr  # noqa: E402


def test_same_ko_paralogs_are_or() -> None:
    gpr, status, _ = infer_gpr({"K1": ["A2", "A1"]}, {"K1": "enzyme"})
    assert gpr == "A1 or A2"
    assert status == "complete_isoenzyme_OR"


def test_explicit_subunit_definitions_do_not_invent_and() -> None:
    gpr, status, reason = infer_gpr(
        {"K1": ["A1"], "K2": ["A2"]},
        {"K1": "enzyme subunit alpha", "K2": "enzyme subunit beta"},
    )
    assert not gpr
    assert status == "incomplete_complex_logic_disabled"
    assert "AND_not_inferred" in reason


def test_noncomplex_kos_for_same_reaction_are_alternative_or() -> None:
    gpr, status, _ = infer_gpr(
        {"K1": ["A1"], "K2": ["A2", "A3"]},
        {"K1": "enzyme isozyme 1", "K2": "enzyme isozyme 2"},
    )
    assert gpr == "A1 or A2 or A3"
    assert status == "complete_database_alternative_OR"


def test_published_conventional_bundle_has_full_ledger_and_required_fields() -> None:
    output = ROOT / "data/processed/hx308/model/conventional_external_draft"
    if not output.exists():
        return
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["input_reactions"] == 981
    assert summary["ledger_reactions"] == 981
    assert summary["chemistry_state_counts"]["A_balanced_database_chemistry_candidate"] == 482
    assert summary["curated_subset_reactions"] == 5
    with (output / "reaction_ledger.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 981
    for field in (
        "confidence_0_4", "review_status", "simulation_active", "reason"
    ):
        assert field in rows[0]
    assert all(row["confidence_0_4"] in {"1", "2", "3"} for row in rows)
