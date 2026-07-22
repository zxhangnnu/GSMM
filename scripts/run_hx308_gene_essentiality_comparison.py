#!/usr/bin/env python3
"""Compare base and ecGSMM single-gene deletion predictions."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

from cobra.io import read_sbml_model

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.enzyme.essentiality import (  # noqa: E402
    compare_gene_essentiality,
    single_gene_deletion_rows,
)
from gsmm.enzyme.pipeline import file_sha256, write_tsv  # noqa: E402


def _run_scenario(
    task: tuple[str, str, float | None, int],
) -> tuple[str, float, dict[str, dict[str, object]]]:
    scenario, model_path, pool_bound, workers = task
    model = read_sbml_model(model_path)
    if pool_bound is not None:
        model.reactions.get_by_id("prot_pool_exchange").upper_bound = pool_bound
    wild_type, rows = single_gene_deletion_rows(model, processes=workers)
    return scenario, wild_type, rows


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-model", required=True)
    parser.add_argument("--ec-model", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()

    base_path = Path(args.base_model)
    ec_path = Path(args.ec_model)
    config_path = Path(args.config)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads(config_path.read_text(encoding="utf-8"))

    tasks: list[tuple[str, str, float | None, int]] = []
    scenario_count = 2 + len(config["protein_pool_scenarios"])
    workers_per_scenario = max(1, args.workers // scenario_count)
    tasks.append(("base", str(base_path), None, workers_per_scenario))
    for scenario, values in config["protein_pool_scenarios"].items():
        tasks.append(
            (
                scenario,
                str(ec_path),
                float(values["effective_pool_g_per_gdw"]),
                workers_per_scenario,
            )
        )
    tasks.append(("infinite_pool", str(ec_path), 1000.0, workers_per_scenario))
    with ProcessPoolExecutor(max_workers=scenario_count) as executor:
        completed = list(executor.map(_run_scenario, tasks))
    wild_type = {scenario: growth for scenario, growth, _ in completed}
    runs = {scenario: rows for scenario, _, rows in completed}

    rows, summary = compare_gene_essentiality(runs, wild_type)
    summary["inputs"] = {
        "base_model": {"path": str(base_path), "sha256": file_sha256(base_path)},
        "ec_model": {"path": str(ec_path), "sha256": file_sha256(ec_path)},
        "config": {"path": str(config_path), "sha256": file_sha256(config_path)},
        "requested_total_workers": args.workers,
        "parallel_scenarios": scenario_count,
        "workers_per_scenario": workers_per_scenario,
        "solver_presolve": True,
    }
    write_tsv(output_dir / "gene_essentiality_comparison.tsv", rows)
    (output_dir / "gene_essentiality_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(summary["status"])
    print(output_dir / "gene_essentiality_summary.json")
    return 0 if summary["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
