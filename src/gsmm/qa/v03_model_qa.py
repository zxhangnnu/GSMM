"""Functional non-regression checks for the iHX308 v0.3 omics candidate."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Mapping, Sequence

import cobra

from gsmm.model_build.v02_models import (
    TASK_ACCEPTANCE_FIELDS,
    TASK_BINDING_FIELDS,
    _energy_cycle_qa,
)
from gsmm.model_build.v03_omics import LAYER_FILES
from gsmm.qa.tasks import run_stage1_tasks, write_task_outputs


SCOPES = {
    "full": "iHX308-GENRE-v0.3-full",
    "simulation_ready": "iHX308-GEM-v0.3-simulation-ready",
    "high_confidence": "iHX308-GEM-v0.3-high-confidence",
}


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write_tsv(
    path: Path,
    fields: Sequence[str],
    rows: Sequence[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _binding_snapshot(root: Path, report_dir: Path) -> Path:
    source_rows = _read_tsv(root / "config/hx308_v02_task_bindings.tsv")
    if not source_rows or any(tuple(row) != TASK_BINDING_FIELDS for row in source_rows):
        raise ValueError("Frozen task-binding schema changed")
    rows: list[dict[str, str]] = []
    for layer, scope in SCOPES.items():
        for source in source_rows:
            row = dict(source)
            row["model_scope"] = scope
            if layer == "high_confidence":
                row["mapping_status"] = "not_configured_declared_capability_loss"
                row["notes"] = "v0.3 topology-preserving high-confidence layer; " + source["notes"]
            else:
                row["notes"] = f"v0.3 {layer} binding inherited unchanged from v0.2; " + source["notes"]
            rows.append(row)
    path = report_dir / "v03_task_binding_snapshot.tsv"
    _write_tsv(path, TASK_BINDING_FIELDS, rows)
    return path


def run_v03_model_qa(root: Path, model_dir: Path, report_dir: Path) -> dict[str, object]:
    manifest = json.loads((model_dir / "manifest.json").read_text(encoding="utf-8"))
    definitions = root / "config/hx308_v02_metabolic_tasks.tsv"
    bindings = _binding_snapshot(root, report_dir)
    models: dict[str, Any] = {}
    summaries: dict[str, object] = {}
    acceptance: list[dict[str, str]] = []
    for layer, scope in SCOPES.items():
        model_path = model_dir / LAYER_FILES[layer]
        models[layer] = cobra.io.read_sbml_model(str(model_path))
        rows, summary = run_stage1_tasks(
            model_path,
            definitions,
            bindings,
            model_scope=scope,
        )
        write_task_outputs(
            rows,
            summary,
            report_dir / f"metabolic_tasks_{layer}.tsv",
            report_dir / f"metabolic_tasks_{layer}_summary.json",
        )
        summaries[layer] = summary
        for row in rows:
            acceptance.append({
                **row,
                "release_interpretation": (
                    "satisfied"
                    if row["status"] == "PASS"
                    else "benchmark_blocker"
                    if layer in {"full", "simulation_ready"}
                    else "declared_high_confidence_capability_loss"
                ),
            })
    _write_tsv(
        report_dir / "v03_task_acceptance_matrix.tsv",
        TASK_ACCEPTANCE_FIELDS,
        acceptance,
    )
    energy = _energy_cycle_qa(models)
    _write_json(report_dir / "energy_cycle_qa.json", energy)
    simulation = summaries["simulation_ready"]
    required_task_gate = simulation["required_task_gate"]
    status = (
        "PASS"
        if required_task_gate == "PASS" and energy["status"] == "PASS"
        else "FAIL"
    )
    result = {
        "schema_version": "hx308-v0.3-functional-qa-1",
        "status": status,
        "model_stage": manifest["build_status"],
        "task_definitions": "config/hx308_v02_metabolic_tasks.tsv",
        "task_binding_policy": "v0.2 bindings inherited unchanged for topology non-regression",
        "task_summaries": summaries,
        "simulation_ready_required_task_gate": required_task_gate,
        "energy_cycle_status": energy["status"],
        "energy_cycle_detected_cycles": energy["layers"]["simulation_ready"]["detected_cycles"],
    }
    _write_json(report_dir / "functional_qa_summary.json", result)
    return result
