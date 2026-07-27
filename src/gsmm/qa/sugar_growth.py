"""Run a carbon-normalized HX-308 monosaccharide growth screen."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

from cobra.io import read_sbml_model

from gsmm.model_build.phenotype_gating import read_gate_config
from gsmm.qa.tasks import apply_condition_bounds, close_all_uptake


FLUX_TOLERANCE = 1e-7


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _defined_base_bounds(bindings_path: Path) -> str:
    with bindings_path.open(newline="", encoding="utf-8") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        matches = [
            row
            for row in rows
            if row["model_scope"] == "v02_template"
            and row["task_id"] == "GROWTH_HX308_SD_GLC40"
        ]
    if len(matches) != 1:
        raise ValueError("Expected one HX308_SD_GLC40 task binding")
    return matches[0]["condition_bounds"]


def _screen_one(
    model: Any,
    base_bounds: str,
    row: dict[str, str],
    carbon_mmol: float,
) -> dict[str, object]:
    with model:
        close_all_uptake(model)
        apply_condition_bounds(model, base_bounds)
        model.reactions.get_by_id("EX_dglc_e").lower_bound = 0.0
        exchange = model.reactions.get_by_id(row["exchange_reaction_id"])
        uptake_limit = carbon_mmol / int(row["carbon_atoms"])
        exchange.lower_bound = -uptake_limit
        model.objective = model.reactions.get_by_id("biomass")
        solution = model.optimize()
        growth = (
            float(solution.objective_value or 0.0)
            if solution.status == "optimal" else 0.0
        )
        uptake = (
            -float(solution.fluxes[exchange.id])
            if solution.status == "optimal" else 0.0
        )
    supports_growth = growth > FLUX_TOLERANCE and uptake > FLUX_TOLERANCE
    if row["phenotype_status"] == "negative":
        interpretation = (
            "consistent_with_reported_negative"
            if not supports_growth else "false_positive"
        )
    elif row["phenotype_status"] == "positive":
        interpretation = (
            "consistent_with_reported_positive"
            if supports_growth else "false_negative"
        )
    elif row["action"] == "close_import_pending_positive_evidence":
        interpretation = "closed_pending_positive_evidence"
    else:
        interpretation = "network_prediction_only"
    return {
        "sugar_id": row["sugar_id"],
        "sugar_class": row["sugar_class"],
        "phenotype_status": row["phenotype_status"],
        "evidence_status": row["evidence_status"],
        "carbon_input_basis": f"{carbon_mmol:g}_C_mmol",
        "exchange_reaction_id": exchange.id,
        "uptake_limit": uptake_limit,
        "solver_status": solution.status,
        "growth_flux": growth,
        "actual_uptake_flux": uptake,
        "supports_growth": supports_growth,
        "interpretation": interpretation,
    }


def run_sugar_growth_screen(
    model_path: Path,
    gate_config_path: Path,
    bindings_path: Path,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    model = read_sbml_model(str(model_path))
    gate_rows = read_gate_config(gate_config_path)
    base_bounds = _defined_base_bounds(bindings_path)
    rows = [
        _screen_one(model, base_bounds, gate, carbon_mmol)
        for carbon_mmol in (60.0, 6.0)
        for gate in gate_rows
    ]
    with model:
        close_all_uptake(model)
        apply_condition_bounds(model, base_bounds)
        model.reactions.get_by_id("EX_dglc_e").lower_bound = 0.0
        model.objective = model.reactions.get_by_id("biomass")
        solution = model.optimize()
        carbon_free_growth = (
            float(solution.objective_value or 0.0)
            if solution.status == "optimal" else 0.0
        )
    summary = {
        "model_path": model_path.resolve().as_posix(),
        "model_sha256": _sha256(model_path),
        "medium_basis": (
            "HX308_SD_GLC40 defined base with all uptake closed, explicit "
            "non-carbon components restored, and glucose removed"
        ),
        "carbon_free_growth": carbon_free_growth,
        "screen_rows": len(rows),
        "reported_positive_false_negatives": sum(
            row["interpretation"] == "false_negative" for row in rows
        ),
        "reported_negative_false_positives": sum(
            row["interpretation"] == "false_positive" for row in rows
        ),
    }
    return rows, summary


def write_sugar_growth_outputs(
    rows: list[dict[str, object]],
    summary: dict[str, object],
    output_tsv: Path,
    output_json: Path,
) -> None:
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    output_json.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
