"""Structural, numerical, provenance, and independent ecGSMM validation."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
from typing import Mapping, Sequence

from cobra.io import read_sbml_model
from cobra.util.solver import linear_reaction_coefficients

from .construction import gpr_to_dnf


def _close(left: float, right: float, tolerance: float = 1e-9) -> bool:
    return abs(left - right) <= tolerance


def validate_bundle(
    *,
    base_model_path: str | Path,
    ec_model_path: str | Path,
    crosswalk_rows: Sequence[Mapping[str, str]],
    pool_bounds: Mapping[str, float],
) -> dict[str, object]:
    base = read_sbml_model(str(base_model_path))
    ec_model = read_sbml_model(str(ec_model_path))
    base_solution = base.optimize()
    canonical_solution = ec_model.optimize()
    pool = ec_model.reactions.get_by_id("prot_pool_exchange")

    sensitivity: dict[str, dict[str, object]] = {}
    for scenario, bound in pool_bounds.items():
        with ec_model:
            pool.upper_bound = float(bound)
            solution = ec_model.optimize()
            sensitivity[scenario] = {
                "pool_bound_g_per_gdw": float(bound),
                "status": solution.status,
                "objective": float(solution.objective_value)
                if solution.status == "optimal"
                else None,
            }

    with ec_model:
        pool.upper_bound = 1000.0
        infinite_solution = ec_model.optimize()

    chemistry_errors = []
    objective_errors = []
    capacity_errors = []
    gpr_branch_errors = []
    base_objective_coefficients = linear_reaction_coefficients(base)
    ec_objective_coefficients = linear_reaction_coefficients(ec_model)
    capacity_groups: dict[tuple[str, str], list[Mapping[str, str]]] = {}
    for row in crosswalk_rows:
        base_reaction = base.reactions.get_by_id(row["base_reaction_id"])
        ec_reaction = ec_model.reactions.get_by_id(row["ec_reaction_id"])
        direction = row["direction"]
        sign = 1.0 if direction == "forward" else -1.0
        expected = {
            met.id: sign * coefficient
            for met, coefficient in base_reaction.metabolites.items()
        }
        observed = {
            met.id: coefficient
            for met, coefficient in ec_reaction.metabolites.items()
            if not met.id.startswith("prot_") and not met.id.startswith("cap_")
        }
        if expected != observed:
            chemistry_errors.append(ec_reaction.id)
        expected_objective = base_objective_coefficients.get(base_reaction, 0.0) * sign
        observed_objective = ec_objective_coefficients.get(ec_reaction, 0.0)
        if not _close(expected_objective, observed_objective):
            objective_errors.append(ec_reaction.id)
        capacity_groups.setdefault((row["base_reaction_id"], direction), []).append(row)

    for (base_reaction_id, direction), rows in sorted(capacity_groups.items()):
        base_reaction = base.reactions.get_by_id(base_reaction_id)
        expected_gpr_branches = set(gpr_to_dnf(base_reaction.gene_reaction_rule))
        observed_gpr_branches = {
            branch
            for row in rows
            for branch in gpr_to_dnf(
                ec_model.reactions.get_by_id(row["ec_reaction_id"]).gene_reaction_rule
            )
        }
        if observed_gpr_branches != expected_gpr_branches:
            gpr_branch_errors.append(
                {
                    "reaction_direction": f"{base_reaction_id}:{direction}",
                    "expected": [";".join(branch) for branch in sorted(expected_gpr_branches)],
                    "observed": [";".join(branch) for branch in sorted(observed_gpr_branches)],
                }
            )
        expected_bounds = (
            (max(0.0, base_reaction.lower_bound), max(0.0, base_reaction.upper_bound))
            if direction == "forward"
            else (max(0.0, -base_reaction.upper_bound), max(0.0, -base_reaction.lower_bound))
        )
        arm_ids = {row.get("capacity_reaction_id", "") for row in rows}
        capacity_ids = {row.get("capacity_metabolite_id", "") for row in rows}
        group_name = f"{base_reaction_id}:{direction}"
        if len(arm_ids) != 1 or "" in arm_ids or len(capacity_ids) != 1 or "" in capacity_ids:
            capacity_errors.append(f"{group_name}:non_unique_capacity_crosswalk")
            continue
        arm_id = next(iter(arm_ids))
        capacity_id = next(iter(capacity_ids))
        if arm_id not in ec_model.reactions or capacity_id not in ec_model.metabolites:
            capacity_errors.append(f"{group_name}:missing_capacity_entity")
            continue
        arm = ec_model.reactions.get_by_id(arm_id)
        capacity = ec_model.metabolites.get_by_id(capacity_id)
        if not (
            _close(arm.lower_bound, expected_bounds[0])
            and _close(arm.upper_bound, expected_bounds[1])
        ):
            capacity_errors.append(f"{group_name}:arm_bounds")
        if arm.metabolites != {capacity: 1.0}:
            capacity_errors.append(f"{group_name}:arm_stoichiometry")
        expected_reactions = {arm_id, *(row["ec_reaction_id"] for row in rows)}
        if {reaction.id for reaction in capacity.reactions} != expected_reactions:
            capacity_errors.append(f"{group_name}:capacity_participants")
        for row in rows:
            derived = ec_model.reactions.get_by_id(row["ec_reaction_id"])
            if not _close(derived.metabolites.get(capacity, 0.0), -1.0):
                capacity_errors.append(f"{row['ec_reaction_id']}:capacity_coefficient")
            if not (
                _close(float(row["direction_lower_bound"]), expected_bounds[0])
                and _close(float(row["direction_upper_bound"]), expected_bounds[1])
            ):
                capacity_errors.append(f"{row['ec_reaction_id']}:crosswalk_bounds")

    constrained_base_ids = {base_reaction_id for base_reaction_id, _ in capacity_groups}
    for base_reaction in base.reactions:
        if not base_reaction.gene_reaction_rule:
            continue
        if base_reaction.id in constrained_base_ids:
            if base_reaction.id in ec_model.reactions:
                gpr_branch_errors.append(
                    {
                        "reaction_direction": f"{base_reaction.id}:split",
                        "expected": ["base_reaction_removed_after_complete_split"],
                        "observed": ["base_reaction_still_present"],
                    }
                )
            continue
        if base_reaction.id not in ec_model.reactions:
            gpr_branch_errors.append(
                {
                    "reaction_direction": f"{base_reaction.id}:conventional",
                    "expected": ["conventional_reaction_retained"],
                    "observed": ["reaction_missing"],
                }
            )
            continue
        observed = ec_model.reactions.get_by_id(base_reaction.id)
        if set(gpr_to_dnf(observed.gene_reaction_rule)) != set(
            gpr_to_dnf(base_reaction.gene_reaction_rule)
        ):
            gpr_branch_errors.append(
                {
                    "reaction_direction": f"{base_reaction.id}:conventional",
                    "expected": [
                        ";".join(branch)
                        for branch in gpr_to_dnf(base_reaction.gene_reaction_rule)
                    ],
                    "observed": [
                        ";".join(branch)
                        for branch in gpr_to_dnf(observed.gene_reaction_rule)
                    ],
                }
            )

    protein_mets = [
        met
        for met in ec_model.metabolites
        if met.id.startswith("prot_") and met.id != "prot_pool"
    ]
    orphan_proteins = [
        met.id
        for met in protein_mets
        if not any(reaction.id.startswith("EC_") for reaction in met.reactions)
    ]
    checks = {
        "base_optimal": base_solution.status == "optimal",
        "canonical_optimal": canonical_solution.status == "optimal",
        "canonical_not_above_base": (
            canonical_solution.status == "optimal"
            and float(canonical_solution.objective_value)
            <= float(base_solution.objective_value) + 1e-8
        ),
        "infinite_pool_optimal": infinite_solution.status == "optimal",
        "infinite_pool_recovers_base": (
            infinite_solution.status == "optimal"
            and abs(
                float(infinite_solution.objective_value)
                - float(base_solution.objective_value)
            )
            <= 1e-6
        ),
        "crosswalk_chemistry_preserved": not chemistry_errors,
        "split_objective_coefficients_preserved": not objective_errors,
        "aggregate_direction_bounds_preserved": not capacity_errors,
        "gpr_branch_semantics_preserved": not gpr_branch_errors,
        "no_orphan_protein_entities": not orphan_proteins,
        "all_pool_scenarios_optimal": all(
            value["status"] == "optimal" for value in sensitivity.values()
        ),
    }
    return {
        "schema_version": "hx308-ecgsmm-validation-1",
        "status": "PASS_WITH_DECLARED_GAPS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "base_objective": float(base_solution.objective_value),
        "canonical_objective": float(canonical_solution.objective_value)
        if canonical_solution.status == "optimal"
        else None,
        "infinite_pool_objective": float(infinite_solution.objective_value)
        if infinite_solution.status == "optimal"
        else None,
        "pool_sensitivity": sensitivity,
        "chemistry_error_reactions": chemistry_errors,
        "objective_error_reactions": objective_errors,
        "capacity_structure_errors": capacity_errors,
        "gpr_branch_errors": gpr_branch_errors,
        "capacity_direction_groups": len(capacity_groups),
        "orphan_proteins": orphan_proteins,
        "roundtrip_counts": {
            "reactions": len(ec_model.reactions),
            "metabolites": len(ec_model.metabolites),
            "genes": len(ec_model.genes),
        },
        "declared_gaps": [
            "No HX-308 total protein measurement or absolute proteomics",
            "No 13C-MFA files were present for reaction-group registration",
            "No quantitative independent ecGSMM phenotype validation dataset",
            "Unknown complex stoichiometries use one copy per GPR AND leaf",
        ],
    }


def write_validation(path: str | Path, report: Mapping[str, object]) -> None:
    Path(path).write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


def evaluate_independent_evidence(
    evidence_rows: Sequence[Mapping[str, str]],
    task_rows: Sequence[Mapping[str, str]],
) -> list[dict[str, str]]:
    """Map independent observations to predeclared metabolic-task outcomes."""

    tasks = {row["task_id"]: row for row in task_rows}
    results: list[dict[str, str]] = []
    for evidence in evidence_rows:
        task_ids = tuple(
            part.strip()
            for part in evidence["model_task_ids"].split(";")
            if part.strip()
        )
        missing = [task_id for task_id in task_ids if task_id not in tasks]
        failed = [
            task_id
            for task_id in task_ids
            if task_id in tasks and tasks[task_id].get("status") != "PASS"
        ]
        if missing:
            status = "ERROR"
            details = "missing_tasks=" + ";".join(missing)
        elif failed:
            status = "FAIL"
            details = "nonpassing_tasks=" + ";".join(failed)
        else:
            status = "PASS"
            details = "all_mapped_tasks_pass=" + ";".join(task_ids)
        results.append(
            {
                **dict(evidence),
                "validation_status": status,
                "model_task_statuses": ";".join(
                    f"{task_id}:{tasks[task_id]['status']}"
                    for task_id in task_ids
                    if task_id in tasks
                ),
                "details": details,
            }
        )
    return results


def validation_summary(rows: Sequence[Mapping[str, str]]) -> dict[str, object]:
    counts = Counter(row["validation_status"] for row in rows)
    all_pass = bool(rows) and counts["PASS"] == len(rows)
    return {
        "schema_version": "hx308-ecgsmm-independent-validation-1",
        "validation_level": "independent_qualitative_pathway_capability",
        "verdict": (
            "PASS_QUALITATIVE_WITH_QUANTITATIVE_GAPS"
            if all_pass
            else "FAIL"
        ),
        "evidence_count": len(rows),
        "status_counts": dict(sorted(counts.items())),
        "calibration_overlap": False,
        "quantitative_growth_exchange_or_flux_validation": False,
        "interpretation": (
            "The cited HX-308 observations were not used to fit kcat or protein-pool "
            "parameters. Passing results establish qualitative pathway capability, not "
            "agreement with time-resolved fermentation magnitudes or 13C fluxes."
        ),
    }
