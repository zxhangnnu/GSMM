"""Model-specific metabolic-task and negative-control runner.

Version 2 bindings may add required/forbidden reactions, forbidden uptake,
net-product metabolites, and a strict JSON carbon-recovery rule. Version 2.1
also distinguishes forward and reverse required flux so reversible reactions
cannot satisfy a pathway task in the biologically wrong direction. Every
target is solved in an isolated model context; task-only demands and
constraints are never written back to the canonical model.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Iterable, Mapping

from gsmm.qa.sbml import sha256_file


RESULT_FIELDS = (
    "model_scope", "model_sha256", "task_id", "area", "test_type", "condition_id",
    "expected", "required_for_release", "status", "objective_flux", "threshold",
    "target_type", "target_ids", "condition_bounds", "required_reaction_ids",
    "required_reverse_reaction_ids",
    "forbidden_reaction_ids", "forbidden_uptake_ids", "net_product_ids",
    "carbon_recovery_rule",
    "solver_status", "target_results_json", "details",
)

CONSTRAINT_FIELDS = (
    "required_reaction_ids", "required_reverse_reaction_ids",
    "forbidden_reaction_ids", "forbidden_uptake_ids", "net_product_ids",
    "carbon_recovery_rule",
)

TASK_SCHEMA_VERSION = "2.1.0"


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
        reaction_id = reaction_id.strip()
        if not reaction_id:
            raise ValueError(f"Missing reaction ID in bound: {item}")
        if reaction_id in bounds:
            raise ValueError(f"Duplicate reaction bound: {reaction_id}")
        lower_bound = float(lower)
        upper_bound = float(upper)
        if not math.isfinite(lower_bound) or not math.isfinite(upper_bound):
            raise ValueError(f"Reaction bounds must be finite: {item}")
        if lower_bound > upper_bound:
            raise ValueError(f"Reaction lower bound exceeds upper bound: {item}")
        bounds[reaction_id] = (lower_bound, upper_bound)
    return bounds


def _binding_text(binding: Mapping[str, Any] | None, field: str) -> str:
    if binding is None:
        return ""
    value = binding.get(field, "")
    return "" if value is None else str(value).strip()


def _split_ids(value: str) -> list[str]:
    identifiers = [item.strip() for item in value.split(";") if item.strip()]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError(f"Duplicate identifiers are not allowed: {value}")
    return identifiers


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


def _close_named_uptake(model: object, reaction_id: str) -> None:
    reaction = model.reactions.get_by_id(reaction_id)
    if reaction_id not in {item.id for item in model.exchanges}:
        raise ValueError(f"Forbidden uptake is not an exchange: {reaction_id}")
    coefficients = list(reaction.metabolites.values())
    if len(coefficients) != 1:
        raise ValueError(f"Exchange has ambiguous uptake convention: {reaction_id}")
    if coefficients[0] < 0:
        reaction.lower_bound = max(0.0, reaction.lower_bound)
    elif coefficients[0] > 0:
        reaction.upper_bound = min(0.0, reaction.upper_bound)
    else:
        raise ValueError(f"Exchange has zero stoichiometric coefficient: {reaction_id}")


def _ensure_demand(model: object, metabolite_id: str) -> object:
    from cobra import Reaction

    metabolite = model.metabolites.get_by_id(metabolite_id)
    reaction_id = f"QA_DEMAND_{metabolite_id}"
    if reaction_id in model.reactions:
        demand = model.reactions.get_by_id(reaction_id)
        if demand.metabolites != {metabolite: -1.0}:
            raise ValueError(f"Existing QA demand has unexpected chemistry: {reaction_id}")
        return demand
    demand = Reaction(reaction_id)
    demand.lower_bound = 0.0
    demand.upper_bound = 1000.0
    demand.add_metabolites({metabolite: -1.0})
    model.add_reactions([demand])
    return demand


def _reject_duplicate_json_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key is not allowed: {key}")
        result[key] = value
    return result


def parse_carbon_recovery_rule(value: str) -> dict[str, Any] | None:
    if not value.strip():
        return None
    try:
        rule = json.loads(value, object_pairs_hook=_reject_duplicate_json_keys)
    except (json.JSONDecodeError, ValueError) as error:
        raise ValueError(f"Malformed carbon_recovery_rule JSON: {error}") from error
    expected = {
        "input_reaction_id", "input_carbon", "product_metabolite_carbons",
        "minimum_fraction", "maximum_fraction",
    }
    if not isinstance(rule, dict) or set(rule) != expected:
        raise ValueError(
            "carbon_recovery_rule must contain exactly " + ",".join(sorted(expected))
        )
    if not isinstance(rule["input_reaction_id"], str) or not rule["input_reaction_id"]:
        raise ValueError("carbon recovery input_reaction_id must be nonempty")
    if not isinstance(rule["product_metabolite_carbons"], dict) or not rule["product_metabolite_carbons"]:
        raise ValueError("carbon recovery products must be a nonempty object")
    fraction_fields = ("minimum_fraction", "maximum_fraction")
    if any(
        isinstance(rule[field], bool)
        or not isinstance(rule[field], (int, float))
        or not math.isfinite(float(rule[field]))
        for field in fraction_fields
    ):
        raise ValueError("carbon recovery fractions must be finite numbers")
    if (
        isinstance(rule["input_carbon"], bool)
        or not isinstance(rule["input_carbon"], int)
        or rule["input_carbon"] <= 0
    ):
        raise ValueError("carbon recovery input_carbon must be a positive integer")
    minimum = float(rule["minimum_fraction"])
    maximum = float(rule["maximum_fraction"])
    if minimum < 0 or maximum < minimum or maximum > 1:
        raise ValueError(
            "carbon recovery fractions must satisfy 0 <= minimum <= maximum <= 1"
        )
    for metabolite_id, carbon in rule["product_metabolite_carbons"].items():
        if not isinstance(metabolite_id, str) or not metabolite_id:
            raise ValueError("carbon recovery product IDs must be nonempty strings")
        if (
            isinstance(carbon, bool)
            or not isinstance(carbon, int)
            or carbon <= 0
        ):
            raise ValueError("carbon recovery product carbons must be positive integers")
    return rule


def _uptake_expression(reaction: object) -> object:
    coefficients = list(reaction.metabolites.values())
    if len(coefficients) != 1:
        raise ValueError(
            f"Carbon input reaction has ambiguous boundary chemistry: {reaction.id}"
        )
    coefficient = float(coefficients[0])
    if not math.isclose(abs(coefficient), 1.0, rel_tol=0.0, abs_tol=1e-12):
        raise ValueError(
            f"Carbon input exchange must use unit stoichiometry (+1 or -1): {reaction.id}"
        )
    if coefficient < 0:
        if reaction.lower_bound >= 0:
            raise ValueError(
                f"Carbon input exchange has no uptake capacity: {reaction.id}"
            )
        return -reaction.flux_expression
    if coefficient > 0:
        if reaction.upper_bound <= 0:
            raise ValueError(
                f"Carbon input exchange has no uptake capacity: {reaction.id}"
            )
        return reaction.flux_expression
    raise ValueError(f"Carbon input reaction has zero coefficient: {reaction.id}")


def _configure_constraints(
    model: object,
    binding: Mapping[str, Any],
    threshold: float,
    *,
    label: str,
) -> tuple[
    list[str], list[str], list[str], list[str], list[str],
    dict[str, Any] | None,
]:
    required = _split_ids(_binding_text(binding, "required_reaction_ids"))
    required_reverse = _split_ids(
        _binding_text(binding, "required_reverse_reaction_ids")
    )
    forbidden = _split_ids(_binding_text(binding, "forbidden_reaction_ids"))
    forbidden_uptake = _split_ids(_binding_text(binding, "forbidden_uptake_ids"))
    net_products = _split_ids(_binding_text(binding, "net_product_ids"))
    if threshold <= 0 and (required or required_reverse or net_products):
        raise ValueError(
            "Tasks with required reactions or net products need a positive threshold"
        )
    if set(required) & set(required_reverse):
        raise ValueError("A reaction cannot be required in both flux directions")
    if (set(required) | set(required_reverse)) & set(forbidden):
        raise ValueError("A reaction cannot be both required and forbidden")
    for reaction_id in forbidden:
        model.reactions.get_by_id(reaction_id).bounds = (0.0, 0.0)
    for reaction_id in forbidden_uptake:
        _close_named_uptake(model, reaction_id)
    for reaction_id in required:
        reaction = model.reactions.get_by_id(reaction_id)
        if reaction.upper_bound < threshold:
            raise ValueError(f"Required reaction cannot carry positive flux: {reaction_id}")
        reaction.lower_bound = max(reaction.lower_bound, threshold)
    for reaction_id in required_reverse:
        reaction = model.reactions.get_by_id(reaction_id)
        if reaction.lower_bound > -threshold:
            raise ValueError(f"Reverse-required reaction cannot carry negative flux: {reaction_id}")
        reaction.upper_bound = min(reaction.upper_bound, -threshold)
    demands: dict[str, object] = {}
    for metabolite_id in net_products:
        demand = _ensure_demand(model, metabolite_id)
        demand.lower_bound = max(demand.lower_bound, threshold)
        demands[metabolite_id] = demand
    rule = parse_carbon_recovery_rule(_binding_text(binding, "carbon_recovery_rule"))
    if rule is not None:
        products = set(rule["product_metabolite_carbons"])
        if not products <= set(net_products):
            raise ValueError("Every carbon recovery product must be declared in net_product_ids")
        input_id = rule["input_reaction_id"]
        if input_id in forbidden_uptake:
            raise ValueError("Carbon input cannot also be a forbidden uptake")
        input_reaction = model.reactions.get_by_id(input_id)
        if input_id not in {item.id for item in model.exchanges}:
            raise ValueError("Carbon recovery input must be an exchange reaction")
        input_carbon = float(rule["input_carbon"]) * _uptake_expression(input_reaction)
        output_carbon = sum(
            float(carbon) * demands[metabolite_id].flux_expression
            for metabolite_id, carbon in rule["product_metabolite_carbons"].items()
        )
        safe_label = "".join(character if character.isalnum() else "_" for character in label)
        minimum = model.problem.Constraint(
            output_carbon - float(rule["minimum_fraction"]) * input_carbon,
            lb=0.0,
            name=f"QA_CARBON_MIN_{safe_label}",
        )
        maximum = model.problem.Constraint(
            output_carbon - float(rule["maximum_fraction"]) * input_carbon,
            ub=0.0,
            name=f"QA_CARBON_MAX_{safe_label}",
        )
        model.add_cons_vars([minimum, maximum])
    return required, required_reverse, forbidden, forbidden_uptake, net_products, rule


def _optimize_reaction(model: object, reaction_id: str) -> tuple[float, str, object]:
    reaction = model.reactions.get_by_id(reaction_id)
    model.objective = reaction
    solution = model.optimize()
    flux = float(solution.objective_value or 0.0) if solution.status == "optimal" else float("nan")
    return flux, solution.status, solution


def _optimize_metabolite(model: object, metabolite_id: str) -> tuple[float, str, object]:
    demand = _ensure_demand(model, metabolite_id)
    return _optimize_reaction(model, demand.id)


def _positive_flux_feasibility(
    model: object, reaction_id: str, threshold: float
) -> tuple[float, str, object]:
    """Find a witness strictly above a positive-flux task threshold."""

    target = model.reactions.get_by_id(reaction_id)
    # Fixing the target avoids both an unnecessary global maximum and GLPK's
    # numerically unreliable zero-objective feasibility primal on this model.
    witness = threshold + max(threshold * 0.01, 1e-12)
    witness = max(target.lower_bound, witness)
    if witness > target.upper_bound:
        raise ValueError(
            f"Positive-flux witness exceeds upper bound for {reaction_id}: "
            f"{witness}>{target.upper_bound}"
        )
    target.bounds = (witness, witness)
    model.objective = target
    solution = model.optimize()
    flux = (
        float(solution.fluxes[reaction_id])
        if solution.status == "optimal"
        else float("nan")
    )
    return flux, solution.status, solution


def _target_diagnostics(
    solution: object,
    model: object,
    required: list[str],
    required_reverse: list[str],
    forbidden: list[str],
    forbidden_uptake: list[str],
    net_products: list[str],
    carbon_rule: Mapping[str, Any] | None,
) -> dict[str, Any]:
    if solution.status != "optimal":
        return {
            "required_reaction_fluxes": {},
            "required_reverse_reaction_fluxes": {},
            "forbidden_reaction_fluxes": {},
            "forbidden_uptake_fluxes": {},
            "net_product_fluxes": {},
            "carbon_recovery_fraction": None,
        }
    required_fluxes = {
        reaction_id: float(solution.fluxes[reaction_id]) for reaction_id in required
    }
    required_reverse_fluxes = {
        reaction_id: float(solution.fluxes[reaction_id])
        for reaction_id in required_reverse
    }
    forbidden_fluxes = {
        reaction_id: float(solution.fluxes[reaction_id]) for reaction_id in forbidden
    }
    forbidden_uptake_fluxes: dict[str, float] = {}
    for reaction_id in forbidden_uptake:
        reaction = model.reactions.get_by_id(reaction_id)
        raw_flux = float(solution.fluxes[reaction_id])
        coefficient = next(iter(reaction.metabolites.values()))
        forbidden_uptake_fluxes[reaction_id] = max(
            0.0, -raw_flux if coefficient < 0 else raw_flux
        )
    product_fluxes = {
        metabolite_id: float(solution.fluxes[f"QA_DEMAND_{metabolite_id}"])
        for metabolite_id in net_products
    }
    recovery: float | None = None
    if carbon_rule is not None:
        input_reaction = model.reactions.get_by_id(carbon_rule["input_reaction_id"])
        raw_input = float(solution.fluxes[input_reaction.id])
        coefficient = next(iter(input_reaction.metabolites.values()))
        uptake = -raw_input if coefficient < 0 else raw_input
        input_carbon = float(carbon_rule["input_carbon"]) * uptake
        output_carbon = sum(
            float(carbon) * product_fluxes[metabolite_id]
            for metabolite_id, carbon in carbon_rule["product_metabolite_carbons"].items()
        )
        recovery = output_carbon / input_carbon if input_carbon > 0 else None
    return {
        "required_reaction_fluxes": required_fluxes,
        "required_reverse_reaction_fluxes": required_reverse_fluxes,
        "forbidden_reaction_fluxes": forbidden_fluxes,
        "forbidden_uptake_fluxes": forbidden_uptake_fluxes,
        "net_product_fluxes": product_fluxes,
        "carbon_recovery_fraction": recovery,
    }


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
    positive_flux_feasibility: bool = False,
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
        "target_type": _binding_text(binding, "target_type"),
        "target_ids": _binding_text(binding, "target_ids"),
        "condition_bounds": _binding_text(binding, "condition_bounds"),
        **{field: _binding_text(binding, field) for field in CONSTRAINT_FIELDS},
        "solver_status": "",
        "target_results_json": "",
        "details": "No model-specific ready binding; this is not a biological pass.",
    }
    if binding is None or binding.get("mapping_status") != "ready":
        if binding is not None and binding.get("notes"):
            base["details"] = binding["notes"]
        return base
    try:
        targets = _split_ids(_binding_text(binding, "target_ids"))
        if not targets:
            raise ValueError("Ready binding has no target IDs")
        threshold = float(definition["threshold"])
        if not math.isfinite(threshold) or threshold < 0:
            raise ValueError("Task threshold must be finite and nonnegative")
        target_type = _binding_text(binding, "target_type")
        feasibility_enabled = (
            positive_flux_feasibility
            and definition["expected"] == "positive_flux"
            and not _binding_text(binding, "carbon_recovery_rule")
        )
        with model as task_model:
            close_all_uptake(task_model)
            apply_condition_bounds(task_model, _binding_text(binding, "condition_bounds"))
            fluxes: list[float] = []
            statuses: list[str] = []
            target_results: list[dict[str, Any]] = []
            for target in targets:
                with task_model as target_model:
                    (
                        required,
                        required_reverse,
                        forbidden,
                        forbidden_uptake,
                        net_products,
                        carbon_rule,
                    ) = _configure_constraints(
                        target_model,
                        binding,
                        threshold,
                        label=f"{definition['task_id']}_{target}",
                    )
                    if target_type == "reaction" and feasibility_enabled:
                        flux, solver_status, solution = _positive_flux_feasibility(
                            target_model, target, threshold
                        )
                    elif target_type == "metabolite" and feasibility_enabled:
                        demand = _ensure_demand(target_model, target)
                        flux, solver_status, solution = _positive_flux_feasibility(
                            target_model, demand.id, threshold
                        )
                    elif target_type == "reaction":
                        flux, solver_status, solution = _optimize_reaction(target_model, target)
                    elif target_type == "metabolite":
                        flux, solver_status, solution = _optimize_metabolite(target_model, target)
                    else:
                        raise ValueError(f"Unsupported target_type: {target_type}")
                    diagnostics = _target_diagnostics(
                        solution,
                        target_model,
                        required,
                        required_reverse,
                        forbidden,
                        forbidden_uptake,
                        net_products,
                        carbon_rule,
                    )
                    target_results.append({
                        "target_id": target,
                        "objective_flux": None if math.isnan(flux) else flux,
                        "solver_status": solver_status,
                        **diagnostics,
                    })
                    fluxes.append(flux)
                    statuses.append(solver_status)
            if any(status != "optimal" for status in statuses):
                base.update({
                    "status": "ERROR",
                    "objective_flux": ";".join(f"{value:.12g}" for value in fluxes),
                    "solver_status": ";".join(statuses),
                    "target_results_json": json.dumps(
                        target_results, ensure_ascii=False, sort_keys=True, separators=(",", ":")
                    ),
                    "details": "At least one target optimization was non-optimal; no zero-flux inference was made.",
                })
                return base
            aggregate = max(abs(value) for value in fluxes) if definition["expected"] == "no_flux" else min(fluxes)
            passed = all(_test_passed(definition["expected"], value, threshold) for value in fluxes)
            base.update({
                "status": "PASS" if passed else "FAIL",
                "objective_flux": ";".join(f"{value:.12g}" for value in fluxes),
                "solver_status": ";".join(statuses),
                "target_results_json": json.dumps(
                    target_results, ensure_ascii=False, sort_keys=True, separators=(",", ":")
                ),
                "details": (
                    f"aggregate={aggregate:.12g}; each target evaluated in an isolated "
                    "model context with required, forbidden, net-product, and carbon "
                    "constraints reapplied; solve_mode="
                    + (
                        "positive_flux_threshold_feasibility"
                        if feasibility_enabled
                        else "objective_maximization"
                    )
                ),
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
    if len({row["task_id"] for row in definitions}) != len(definitions):
        raise ValueError("Task definition IDs must be unique")
    binding_rows = [
        row for row in read_tsv(bindings_path) if row["model_scope"] == model_scope
    ]
    if len({row["task_id"] for row in binding_rows}) != len(binding_rows):
        raise ValueError(f"Task binding IDs must be unique within {model_scope}")
    bindings = {row["task_id"]: row for row in binding_rows}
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
        "task_schema_version": TASK_SCHEMA_VERSION,
        "target_solve_mode": "independent_isolated_model_context",
        "constraint_capabilities": list(CONSTRAINT_FIELDS),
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
