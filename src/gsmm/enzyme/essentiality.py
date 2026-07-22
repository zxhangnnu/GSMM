"""Reproducible gene-essentiality comparison for base and ecGSMM models."""

from __future__ import annotations

from collections import Counter
import math
from typing import Mapping, Sequence

import cobra
from cobra.flux_analysis import single_gene_deletion


def single_gene_deletion_rows(
    model: cobra.Model, *, processes: int
) -> tuple[float, dict[str, dict[str, object]]]:
    """Return wild-type growth and normalized single-gene deletion results."""

    # optlang's GLPK "auto" maps simplex presolve to OFF. Explicit presolve
    # avoids severe long-tail degeneracy in the large explicit ecGSMM while
    # leaving the LP formulation and optimum unchanged.
    if hasattr(model.solver.configuration, "presolve"):
        model.solver.configuration.presolve = True
    wild_type = model.optimize()
    if wild_type.status != "optimal" or wild_type.objective_value is None:
        raise RuntimeError(f"Wild-type model did not solve optimally: {wild_type.status}")
    wild_type_growth = float(wild_type.objective_value)
    if wild_type_growth <= 0:
        raise RuntimeError(f"Wild-type objective must be positive: {wild_type_growth}")

    deletion = single_gene_deletion(model, processes=max(1, processes))
    rows: dict[str, dict[str, object]] = {}
    for index, result in deletion.iterrows():
        raw_genes = result.get("ids", index)
        if isinstance(raw_genes, str):
            genes = (raw_genes,)
        else:
            genes = tuple(sorted(str(gene) for gene in raw_genes))
        if len(genes) != 1:
            raise ValueError(f"Expected one deleted gene, found {genes}")
        raw_growth = result["growth"]
        optimal = str(result["status"]) == "optimal"
        growth = (
            max(0.0, float(raw_growth))
            if optimal
            and raw_growth is not None
            and math.isfinite(float(raw_growth))
            else None
        )
        rows[genes[0]] = {
            "growth": growth,
            "growth_ratio": growth / wild_type_growth if growth is not None else None,
            "status": str(result["status"]),
        }
    return wild_type_growth, rows


def compare_gene_essentiality(
    runs: Mapping[str, Mapping[str, Mapping[str, object]]],
    wild_type_growth: Mapping[str, float],
    *,
    thresholds: Sequence[float] = (0.01, 0.1, 0.5),
) -> tuple[list[dict[str, object]], dict[str, object]]:
    """Compare normalized deletion results and enforce topology equivalence."""

    required = {"base", "infinite_pool"}
    if not required.issubset(runs):
        raise ValueError(f"Missing required runs: {sorted(required - set(runs))}")
    gene_sets = {scenario: set(results) for scenario, results in runs.items()}
    reference_genes = gene_sets["base"]
    unequal_gene_sets = {
        scenario: {
            "missing_from_scenario": sorted(reference_genes - genes),
            "extra_in_scenario": sorted(genes - reference_genes),
        }
        for scenario, genes in gene_sets.items()
        if genes != reference_genes
    }
    nonoptimal_deletions = {
        scenario: sorted(
            gene
            for gene, result in results.items()
            if str(result["status"]) != "optimal"
        )
        for scenario, results in runs.items()
    }
    nonoptimal_deletions = {
        scenario: genes
        for scenario, genes in nonoptimal_deletions.items()
        if genes
    }

    scenario_names = list(runs)
    output_rows: list[dict[str, object]] = []
    for gene in sorted(set().union(*gene_sets.values())):
        row: dict[str, object] = {"gene_id": gene}
        for scenario in scenario_names:
            result = runs[scenario].get(gene)
            row[f"{scenario}_growth"] = result["growth"] if result else ""
            row[f"{scenario}_growth_ratio"] = (
                result["growth_ratio"] if result else ""
            )
            row[f"{scenario}_status"] = result["status"] if result else "missing"
        output_rows.append(row)

    threshold_summaries: dict[str, object] = {}
    for threshold in thresholds:
        optimal_sets = {
            scenario: {
                gene
                for gene, result in results.items()
                if str(result["status"]) == "optimal"
            }
            for scenario, results in runs.items()
        }
        essential_sets = {
            scenario: {
                gene
                for gene, result in results.items()
                if str(result["status"]) == "optimal"
                and float(result["growth_ratio"]) <= threshold
            }
            for scenario, results in runs.items()
        }
        topology_comparable = optimal_sets["base"] & optimal_sets["infinite_pool"]
        base_essential = essential_sets["base"] & topology_comparable
        infinite_essential = (
            essential_sets["infinite_pool"] & topology_comparable
        )
        union = base_essential | infinite_essential
        threshold_summaries[str(threshold)] = {
            "essential_counts": {
                scenario: len(genes) for scenario, genes in essential_sets.items()
            },
            "base_vs_infinite_pool": {
                "shared": len(base_essential & infinite_essential),
                "base_only": sorted(base_essential - infinite_essential),
                "infinite_pool_only": sorted(infinite_essential - base_essential),
                "jaccard": len(base_essential & infinite_essential) / len(union)
                if union
                else 1.0,
            },
            "resource_conditional_essential": {
                scenario: sorted(
                    (genes & optimal_sets[scenario] & optimal_sets["infinite_pool"])
                    - essential_sets["infinite_pool"]
                )
                for scenario, genes in essential_sets.items()
                if scenario not in required
            },
        }

    primary_threshold = str(thresholds[0])
    primary_comparison = threshold_summaries[primary_threshold][
        "base_vs_infinite_pool"
    ]
    gate_pass = (
        not unequal_gene_sets
        and not nonoptimal_deletions
        and not primary_comparison["base_only"]
        and not primary_comparison["infinite_pool_only"]
    )
    status_counts = Counter(
        str(result["status"])
        for scenario_results in runs.values()
        for result in scenario_results.values()
    )
    summary = {
        "schema_version": "hx308-gene-essentiality-comparison-2",
        "status": "PASS" if gate_pass else "FAIL",
        "topology_equivalence_gate": {
            "threshold": thresholds[0],
            "gene_sets_identical": not unequal_gene_sets,
            "all_deletion_solves_optimal": not nonoptimal_deletions,
            "base_and_infinite_pool_essential_sets_identical": (
                not primary_comparison["base_only"]
                and not primary_comparison["infinite_pool_only"]
            ),
        },
        "wild_type_growth": dict(wild_type_growth),
        "gene_count": len(reference_genes),
        "gene_set_differences": unequal_gene_sets,
        "nonoptimal_deletions": nonoptimal_deletions,
        "solver_status_counts": dict(sorted(status_counts.items())),
        "thresholds": threshold_summaries,
        "interpretation": (
            "Only finite-pool essentials absent from the infinite-pool set are "
            "classified as enzyme-resource-conditional. Base versus infinite-pool "
            "differences indicate a structural ecModel defect. Non-optimal "
            "deletions are excluded from classification and fail the gate."
        ),
    }
    return output_rows, summary
