#!/usr/bin/env python3
"""Run protein-pool, kcat-interval, and task sensitivity for eciHX308."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import multiprocessing
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cobra.io import read_sbml_model  # noqa: E402
from gsmm.enzyme.sensitivity import apply_kcat_scenario  # noqa: E402
from gsmm.qa.tasks import read_tsv, run_task, sha256_file  # noqa: E402


_TASK_MODEL = None
_TASK_BINDINGS: dict[str, dict[str, str]] = {}
_TASK_MODEL_SCOPE = ""
_TASK_GROUP_NAME = ""


def run_task_definition(
    job: tuple[dict[str, str], str, int, int, int]
) -> dict[str, object]:
    """Evaluate one task target against the scenario model inherited by fork."""

    definition, target_id, task_index, target_index, target_count = job
    binding = _TASK_BINDINGS.get(definition["task_id"])
    if binding is not None and target_count > 1:
        binding = {**binding, "target_ids": target_id}
    result = run_task(
        _TASK_MODEL,
        definition,
        binding,
        model_scope=_TASK_MODEL_SCOPE,
        model_sha256=f"sensitivity:{_TASK_GROUP_NAME}_mid",
        positive_flux_feasibility=True,
    )
    return {
        "scenario": f"{_TASK_GROUP_NAME}_mid",
        "task_id": result["task_id"],
        "status": result["status"],
        "objective_flux": result["objective_flux"],
        "solver_status": result["solver_status"],
        "details": result["details"],
        "_task_index": task_index,
        "_target_index": target_index,
        "_target_count": target_count,
    }


def combine_task_targets(
    partial_rows: list[dict[str, object]],
) -> list[dict[str, object]]:
    """Restore the original task rows after independent target evaluation."""

    grouped: dict[int, list[dict[str, object]]] = {}
    for row in partial_rows:
        grouped.setdefault(int(row["_task_index"]), []).append(row)
    combined: list[dict[str, object]] = []
    for task_index in sorted(grouped):
        rows = sorted(grouped[task_index], key=lambda row: int(row["_target_index"]))
        clean_rows = [
            {key: value for key, value in row.items() if not key.startswith("_")}
            for row in rows
        ]
        if len(clean_rows) == 1:
            combined.append(clean_rows[0])
            continue
        statuses = [str(row["status"]) for row in clean_rows]
        if "ERROR" in statuses:
            status = "ERROR"
        elif "FAIL" in statuses:
            status = "FAIL"
        elif "NOT_CONFIGURED" in statuses:
            status = "NOT_CONFIGURED"
        else:
            status = "PASS"
        first = clean_rows[0]
        combined.append(
            {
                **first,
                "status": status,
                "objective_flux": ";".join(
                    str(row["objective_flux"]) for row in clean_rows
                ),
                "solver_status": ";".join(
                    str(row["solver_status"]) for row in clean_rows
                ),
                "details": (
                    f"{len(clean_rows)} targets evaluated independently in parallel; "
                    "statuses=" + ";".join(statuses)
                ),
            }
        )
    return combined


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        if not rows:
            return
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def run_group(payload: dict[str, object]) -> dict[str, object]:
    """Build and evaluate one independent sensitivity group in a worker."""

    group_name = str(payload["group_name"])
    kcat = str(payload["kcat"])
    ml_only = bool(payload["ml_only"])
    pools = tuple(str(value) for value in payload["pools"])
    run_tasks = bool(payload["run_tasks"])
    pool_bounds = {
        str(name): float(value)
        for name, value in dict(payload["pool_bounds"]).items()
    }

    model = read_sbml_model(str(payload["model"]))
    if hasattr(model.solver.configuration, "presolve"):
        model.solver.configuration.presolve = True
    model.solver.configuration.tolerances.feasibility = 1e-9
    if hasattr(model.solver.configuration, "_smcp"):
        from swiglpk import GLP_DUAL

        model.solver.configuration._smcp.meth = GLP_DUAL
    changed_parameter_rows = 0
    if kcat != "point" or ml_only:
        changed_parameter_rows = apply_kcat_scenario(
            model,
            read_tsv(Path(str(payload["parameters"]))),
            kcat,
            ml_only=ml_only,
        )

    objective_rows: list[dict[str, object]] = []
    for pool in pools:
        model.reactions.prot_pool_exchange.upper_bound = pool_bounds[pool]
        solution = model.optimize()
        objective_rows.append(
            {
                "scenario": f"{group_name}_{pool}",
                "kcat_scenario": kcat,
                "kcat_scope": "ml_only" if ml_only else "all_parameters",
                "protein_pool_scenario": pool,
                "protein_pool_bound_g_per_gdw": pool_bounds[pool],
                "solver_status": solution.status,
                "objective": float(solution.objective_value)
                if solution.status == "optimal"
                else "",
            }
        )

    task_rows: list[dict[str, object]] = []
    effective_task_workers = 0
    if run_tasks:
        definitions = read_tsv(Path(str(payload["definitions"])))
        model_scope = str(payload["model_scope"])
        bindings = {
            row["task_id"]: row
            for row in read_tsv(Path(str(payload["bindings"])))
            if row["model_scope"] == model_scope
        }
        model.reactions.prot_pool_exchange.upper_bound = pool_bounds["mid"]
        jobs: list[tuple[dict[str, str], str, int, int, int]] = []
        for task_index, definition in enumerate(definitions):
            binding = bindings.get(definition["task_id"])
            targets = (
                tuple(
                    part
                    for part in binding.get("target_ids", "").split(";")
                    if part
                )
                if binding is not None
                else ()
            )
            if not targets:
                targets = ("",)
            jobs.extend(
                (definition, target_id, task_index, target_index, len(targets))
                for target_index, target_id in enumerate(targets)
            )
        requested_task_workers = int(payload["task_workers_per_group"])
        effective_task_workers = max(
            1, min(requested_task_workers, len(jobs))
        )
        global _TASK_MODEL, _TASK_BINDINGS, _TASK_MODEL_SCOPE, _TASK_GROUP_NAME
        _TASK_MODEL = model
        _TASK_BINDINGS = bindings
        _TASK_MODEL_SCOPE = model_scope
        _TASK_GROUP_NAME = group_name
        if effective_task_workers > 1:
            if "fork" not in multiprocessing.get_all_start_methods():
                raise RuntimeError(
                    "Parallel task sensitivity requires the POSIX fork start method"
                )
            context = multiprocessing.get_context("fork")
            with context.Pool(processes=effective_task_workers) as pool:
                partial_rows = pool.map(run_task_definition, jobs)
        else:
            partial_rows = [run_task_definition(job) for job in jobs]
        task_rows = combine_task_targets(partial_rows)
        _TASK_MODEL = None
        _TASK_BINDINGS = {}
    return {
        "group_name": group_name,
        "worker_pid": os.getpid(),
        "changed_parameter_rows": changed_parameter_rows,
        "task_worker_count": effective_task_workers,
        "objective_rows": objective_rows,
        "task_rows": task_rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", required=True)
    parser.add_argument("--base-model", required=True)
    parser.add_argument("--parameters", required=True)
    parser.add_argument("--proteins", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--definitions", required=True)
    parser.add_argument("--bindings", required=True)
    parser.add_argument("--model-scope", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--workers",
        type=int,
        default=5,
        help="Independent sensitivity groups to evaluate concurrently (default: 5).",
    )
    parser.add_argument(
        "--task-workers-per-group",
        type=int,
        default=8,
        help="Forked task/target workers for each endpoint group (default: 8).",
    )
    args = parser.parse_args()

    config = json.loads(Path(args.config).read_text(encoding="utf-8"))
    pool_bounds = {
        name: float(values["effective_pool_g_per_gdw"])
        for name, values in config["protein_pool_scenarios"].items()
    }
    objective_rows: list[dict[str, object]] = []
    task_rows: list[dict[str, object]] = []
    groups = (
        ("global_lower", "lower", False, ("conservative", "mid", "permissive"), True),
        ("global_point", "point", False, ("conservative", "mid", "permissive"), False),
        ("global_upper", "upper", False, ("conservative", "mid", "permissive"), True),
        ("ml_only_lower", "lower", True, ("mid",), True),
        ("ml_only_upper", "upper", True, ("mid",), True),
    )
    payloads = [
        {
            "group_name": group_name,
            "kcat": kcat,
            "ml_only": ml_only,
            "pools": pools,
            "run_tasks": run_tasks,
            "pool_bounds": pool_bounds,
            "model": args.model,
            "base_model": args.base_model,
            "parameters": args.parameters,
            "proteins": args.proteins,
            "definitions": args.definitions,
            "bindings": args.bindings,
            "model_scope": args.model_scope,
            "task_workers_per_group": args.task_workers_per_group,
        }
        for group_name, kcat, ml_only, pools, run_tasks in groups
    ]
    worker_count = max(1, min(args.workers, len(payloads)))
    with ProcessPoolExecutor(max_workers=worker_count) as executor:
        group_results = list(executor.map(run_group, payloads))
    for result in group_results:
        objective_rows.extend(result["objective_rows"])
        task_rows.extend(result["task_rows"])

    output_dir = Path(args.output_dir)
    write_rows(output_dir / "parameter_sensitivity.tsv", objective_rows)
    write_rows(output_dir / "task_sensitivity.tsv", task_rows)
    task_status_counts = {
        status: sum(row["status"] == status for row in task_rows)
        for status in ("PASS", "FAIL", "NOT_CONFIGURED", "ERROR")
    }
    summary = {
        "schema_version": "hx308-ecgsmm-sensitivity-1",
        "model_sha256": sha256_file(Path(args.model)),
        "objective_scenario_count": len(objective_rows),
        "objective_nonoptimal_count": sum(
            row["solver_status"] != "optimal" for row in objective_rows
        ),
        "task_scenario_count": 4,
        "task_result_count": len(task_rows),
        "parallel_worker_count": worker_count,
        "worker_pids": sorted({result["worker_pid"] for result in group_results}),
        "task_workers_per_group": args.task_workers_per_group,
        "solver_presolve": True,
        "solver_feasibility_tolerance": 1e-9,
        "glpk_simplex_method": "dual",
        "positive_flux_task_solve_mode": "threshold_feasibility",
        "maximum_concurrent_task_workers": sum(
            result["task_worker_count"] for result in group_results
        ),
        "changed_parameter_rows_by_group": {
            result["group_name"]: result["changed_parameter_rows"]
            for result in group_results
        },
        "task_status_counts": task_status_counts,
        "task_gate": (
            "PASS" if task_status_counts["PASS"] == len(task_rows) else "FAIL"
        ),
        "interpretation": (
            "Global lower/upper scenarios move every parameter to its recorded interval "
            "bound and are deliberately correlated worst cases; ML-only scenarios isolate "
            "the newly integrated prediction uncertainty."
        ),
    }
    (output_dir / "sensitivity_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, sort_keys=True))
    return 0 if (
        summary["objective_nonoptimal_count"] == 0
        and summary["task_gate"] == "PASS"
    ) else 1


if __name__ == "__main__":
    raise SystemExit(main())
