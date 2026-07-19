from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v03_omics import (  # noqa: E402
    DECISION_FIELDS,
    _aggregate_omics,
    _apply_layer_decisions,
    _validate_decisions,
)


def _decisions() -> list[dict[str, str]]:
    with (ROOT / "config/hx308_v03_metabolite_identity_decisions.tsv").open(
        encoding="utf-8", newline=""
    ) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_v03_identity_decisions_are_explicit_and_topology_preserving() -> None:
    rows = _decisions()
    assert rows
    assert all(tuple(row) == DECISION_FIELDS for row in rows)
    assert {row["kegg_compound_id"] for row in rows} == {"C16300", "C16513"}
    assert all(row["action"] == "add_kegg_annotation_to_existing_entity" for row in rows)
    assert all("not_compartment_direction_concentration_or_flux" in row["omics_use_policy"] for row in rows)
    assert all("No metabolite, reaction, bound, GPR, or compartment is added" in row["rationale"] for row in rows)


def test_generated_expression_summary_declares_no_flux_constraint() -> None:
    path = ROOT / "reports/hx308-v03-expression-evidence/summary.json"
    if not path.is_file():
        pytest.skip("generated expression evidence is not present")
    import json

    summary = json.loads(path.read_text(encoding="utf-8"))
    assert summary["status"] == "PASS"
    assert summary["model_gene_mapping_fraction"] == 1.0
    assert summary["integration_policy"]["model_change"].startswith("none;")


def test_v03_decisions_require_matching_level1_omics_evidence() -> None:
    omics = _aggregate_omics([
        {"feature_id": "f1", "kegg_compound_id": "C16300", "level": "level1", "formula": "C18H28O2"},
        {"feature_id": "f2", "kegg_compound_id": "C16513", "level": "level1", "formula": "C22H34O2"},
    ])
    validated = _validate_decisions(_decisions(), omics)
    assert len(validated) == 2
    broken = {key: value for key, value in omics.items()}
    broken["C16300"] = {**broken["C16300"], "best_level": "level2"}
    with pytest.raises(ValueError, match="identification level mismatch"):
        _validate_decisions(_decisions(), broken)


def test_v03_rejects_conflicting_existing_kegg_annotation() -> None:
    cobra = pytest.importorskip("cobra")
    model = cobra.Model("test")
    metabolite = cobra.Metabolite(
        "c184(3)[e]", name="stearidonic acid", formula="C18H28O2", compartment="e"
    )
    metabolite.annotation["kegg.compound"] = "C99999"
    model.add_metabolites([metabolite])
    omics = _aggregate_omics([
        {"feature_id": "f1", "kegg_compound_id": "C16300", "level": "level1", "formula": "C18H28O2"},
        {"feature_id": "f2", "kegg_compound_id": "C16513", "level": "level1", "formula": "C22H34O2"},
    ])
    with pytest.raises(ValueError, match="Conflicting KEGG annotation"):
        _apply_layer_decisions(model, "simulation_ready", _decisions(), omics)
