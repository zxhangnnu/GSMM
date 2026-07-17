"""Model-specific Stage 1 metabolic-task and negative-control runner."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Iterable

from gsmm.qa.sbml import sha256_file


RESULT_FIELDS = (
    "model_scope", "model_sha256", "task_id", "area", "test_type", "condition_id",
    "expected", "required_for_release", "status", "objective_flux", "threshold",
    "target_ids", "solver_status", "details",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_bounds(value: str) -> dict[str, tuple[float, float]]:
    bounds: dict[str, tuple[float, float]] = {}
    if not value.strip():
        return bounds
    for item in value.split(";"):
        reaction_id, separator, pair = item.partition("=")
        if not separator:
            raise ValueError(f"Malformed exchange bound: {item}")
        lower, separator, upper = pair.partition(",")
        if not separator:
            raise ValueError(f"Malformed lower,upper bound: {item}")
        bounds[reaction_id] = (float(lower), float(upper))
    return bounds


def close_all_uptake(model: object) -> None:
    for reaction in model.exchanges:
        coefficients = list(reaction.metabolites.values())
        if len(coefficients) != 1:
            reaction.bounds = (0.0, 0.0)  # Ambiguous boundary convention: close conservatively.
        elif coefficients[0] < 0 and reaction.lower_bound < 0:
            reaction.lower_bound = 0.0
        elif coefficients[0] > 0 and reaction.upper_bound > 0:
            reaction.upper_bound = 0.0


def apply_condition_bounds(model: object, encoded_bounds: str) -> None:
    """Apply explicit task-condition bounds to exchanges or internal reactions."""
    for reaction_id, (lower, upper) in parse_bounds(encoded_bounds).items():
        reaction = model.reactions.get_by_id(reaction_id)
        reaction.bounds = (lower, upper)


def _optimize_reaction(model: object, reaction_id: str) -> tuple[float, str]:
    reaction = model.reactions.get_by_id(reaction_id)
    model.objective = reaction
    solution = model.optimize()
    flux = float(solution.objective_value or 0.0) if solution.status == "optimal" else float("nan")
    return flux, solution.status


def _optimize_metabolite(model: object, metabolite_id: str) -> tuple[float, str]:
    from cobra import Reaction

    metabolite = model.metabolites.get_by_id(metabolite_id)
    reaction_id = f"QA_DEMAND_{metabolite_id}"
    if reaction_id in model.reactions:
        demand = model.reactions.get_by_id(reaction_id)
    else:
        demand = Reaction(reaction_id)
        demand.lower_bound = 0.0
        demand.upper_bound = 1000.0
        demand.add_metabolites({metabolite: -1.0})
        model.add_reactions([demand])
    return _optimize_reaction(model, reaction_id)


def _test_passed(expected: str, value: float, threshold: float) -> bool:
    if expected == "no_flux":
        return abs(value) <= threshold
    if expected == "positive_flux":
        return value > threshold
    raise ValueError(f"Unsupported expected result: {expected}")


def run_task(
    model: object,
    definition: dict[str, str],
    binding: dict[str, str] | None,
    *,
    model_scope: str,
    model_sha256: str,
) -> dict[str, str]:
    base = {
        "model_scope": model_scope,
        "model_sha256": model_sha256,
        "task_id": definition["task_id"],
        "area": definition["area"],
        "test_type": definition["test_type"],
        "condition_id": definition["condition_id"],
        "expected": definition["expected"],
        "required_for_release": definition["required_for_release"],
        "status": "NOT_CONFIGURED",
        "objective_flux": "",
        "threshold": definition["threshold"],
        "target_ids": "" if binding is None else binding.get("target_ids", ""),
        "solver_status": "",
        "details": "No model-specific ready binding; this is not a biological pass.",
    }
    if binding is None or binding.get("mapping_status") != "ready":
        if binding is not None and binding.get("notes"):
            base["details"] = binding["notes"]
        return base
    targets = [item for item in binding.get("target_ids", "").split(";") if item]
    if not targets:
        base["status"] = "ERROR"
        base["details"] = "Ready binding has no target IDs."
        return base
    threshold = float(definition["threshold"])
    try:
        with model as task_model:
            close_all_uptake(task_model)
            apply_condition_bounds(task_model, binding.get("condition_bounds", ""))
            fluxes: list[float] = []
            statuses: list[str] = []
            for target in targets:
                if binding["target_type"] == "reaction":
                    flux, solver_status = _optimize_reaction(task_model, target)
                elif binding["target_type"] == "metabolite":
                    flux, solver_status = _optimize_metabolite(task_model, target)
                else:
                    raise ValueError(f"Unsupported target_type: {binding['target_type']}")
                fluxes.append(flux)
                statuses.append(solver_status)
            if any(status != "optimal" for status in statuses):
                base.update({
                    "status": "ERROR",
                    "objective_flux": ";".join(f"{value:.12g}" for value in fluxes),
                    "solver_status": ";".join(statuses),
                    "details": "At least one target optimization was non-optimal; no zero-flux inference was made.",
                })
                return base
            aggregate = max(abs(value) for value in fluxes) if definition["expected"] == "no_flux" else min(fluxes)
            passed = all(_test_passed(definition["expected"], value, threshold) for value in fluxes)
            base.update({
                "status": "PASS" if passed else "FAIL",
                "objective_flux": ";".join(f"{value:.12g}" for value in fluxes),
                "solver_status": ";".join(statuses),
                "details": f"aggregate={aggregate:.12g}; each target evaluated independently",
            })
    except Exception as error:  # Keep a complete task ledger instead of aborting at the first mapping error.
        base["status"] = "ERROR"
        base["details"] = f"{type(error).__name__}: {error}"
    return base


def run_stage1_tasks(
    model_path: Path,
    definitions_path: Path,
    bindings_path: Path,
    *,
    model_scope: str,
) -> tuple[list[dict[str, str]], dict[str, object]]:
    import cobra

    model = cobra.io.read_sbml_model(str(model_path))
    model_hash = sha256_file(model_path)
    definitions = read_tsv(definitions_path)
    bindings = {
        row["task_id"]: row
        for row in read_tsv(bindings_path)
        if row["model_scope"] == model_scope
    }
    rows = [
        run_task(model, definition, bindings.get(definition["task_id"]), model_scope=model_scope, model_sha256=model_hash)
        for definition in definitions
    ]
    required = [row for row in rows if row["required_for_release"] == "true"]
    if any(row["status"] in {"FAIL", "ERROR"} for row in required):
        gate = "FAIL"
    elif any(row["status"] == "NOT_CONFIGURED" for row in required):
        gate = "INCOMPLETE"
    else:
        gate = "PASS"
    summary = {
        "model_scope": model_scope,
        "model_path": model_path.as_posix(),
        "model_sha256": model_hash,
        "definition_sha256": sha256_file(definitions_path),
        "binding_sha256": sha256_file(bindings_path),
        "task_count": len(rows),
        "status_counts": {
            status: sum(row["status"] == status for row in rows)
            for status in ("PASS", "FAIL", "NOT_CONFIGURED", "ERROR")
        },
        "required_task_gate": gate,
        "gate_rule": "FAIL on required FAIL/ERROR; INCOMPLETE on required NOT_CONFIGURED; PASS only when every required task passes",
    }
    return rows, summary


def write_task_outputs(rows: Iterable[dict[str, str]], summary: dict[str, object], tsv_path: Path, json_path: Path) -> None:
    rows = list(rows)
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RESULT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    json_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
