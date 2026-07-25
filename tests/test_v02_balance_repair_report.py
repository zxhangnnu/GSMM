from __future__ import annotations

import csv
import json
from math import isclose
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
REPORT_ROOT = REPO_ROOT / "reports/hx308-v02-balance-repaired"


def _metrics() -> dict[str, dict[str, str]]:
    with (REPORT_ROOT / "paired_metrics.tsv").open(
        encoding="utf-8",
        newline="",
    ) as handle:
        return {
            row["metric"]: row
            for row in csv.DictReader(handle, delimiter="\t")
        }


def test_report_binds_the_retained_reaction_candidate() -> None:
    manifest = json.loads(
        (REPORT_ROOT / "manifest.json").read_text(encoding="utf-8")
    )
    assert manifest["status"] == "V02_BALANCE_REPAIR_COMPARISON_COMPLETE"
    assert manifest["release_candidate"] is True
    assert manifest["release_eligible"] is False
    assert manifest["reactions_deleted"] == []
    assert manifest["swap_constraints_added"] is False
    assert manifest["tasks"] == {
        "total": 17,
        "pass": 17,
        "fail": 0,
        "error": 0,
    }


def test_report_shows_balance_gain_without_function_loss() -> None:
    metrics = _metrics()
    assert metrics["reactions"]["v0.2-balance-repaired"] == "3015"
    assert metrics["metabolites"]["v0.2-balance-repaired"] == "2576"
    assert metrics["genes"]["v0.2-balance-repaired"] == "1648"
    assert metrics["target_six_formal_imbalances"][
        "v0.2-balance-repaired"
    ] == "0"
    assert metrics["memote_mass_balance_failures"][
        "v0.2-balance-repaired"
    ] == "1"
    assert metrics["memote_charge_balance_failures"][
        "v0.2-balance-repaired"
    ] == "0"
    assert metrics["metabolic_tasks_pass"]["v0.2-balance-repaired"] == "17"
    assert metrics["default_biomass_flux"]["delta"] == "+0"
    assert float(metrics["memote_total_score"]["delta"]) > 0


def test_tag_report_separates_pool_units_from_physical_flux() -> None:
    with (REPORT_ROOT / "task_comparison.tsv").open(
        encoding="utf-8",
        newline="",
    ) as handle:
        tasks = {
            row["task_id"]: row
            for row in csv.DictReader(handle, delimiter="\t")
        }
    tag = tasks["TAG_SYNTHESIS"]
    assert tag["pool_unit_scale"] == "125"
    assert isclose(
        float(tag["v0.2-balance-repaired_raw_objective_flux"]) * 125,
        float(tag["v0.2-balance-repaired_physical_equivalent_flux"]),
        rel_tol=1e-12,
        abs_tol=1e-12,
    )
    assert abs(
        float(tag["v0.2-balance-repaired_physical_equivalent_flux"])
        - float(tag["v0.2_objective_flux"])
    ) < 1e-12
