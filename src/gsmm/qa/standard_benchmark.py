"""Reproducible post-build benchmark suite for genome-scale metabolic models.

The runner translates the network-evaluation steps in Thiele and Palsson's
Nature Protocols reconstruction protocol into deterministic COBRApy analyses,
then adds current interoperability, solution-space and phenotype checks.  It
never converts an in-silico result into experimental validation: missing
phenotype datasets are recorded explicitly as ``NOT_AVAILABLE``.
"""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import platform
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from gsmm.qa.tasks import apply_condition_bounds, close_all_uptake, read_tsv


SCHEMA_VERSION = "1.0.0"
STOICHIOMETRIC_TOLERANCE = 1e-9
FLUX_TOLERANCE = 1e-7
REPORT_DECIMAL_PLACES = 7


def _finite(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _format(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    number = _finite(value)
    if number is not None:
        return str(_canonical_float(number))
    return "" if value is None else str(value)


def _canonical_float(value: float) -> float:
    """Report only precision justified by the default LP feasibility tolerance."""
    rounded = round(float(value), REPORT_DECIMAL_PLACES)
    return 0.0 if rounded == 0.0 else rounded


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _normalize_json_numbers(value: Any) -> Any:
    """Canonicalize floating-point results to the suite's reporting precision."""
    if isinstance(value, bool) or value is None:
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("Benchmark JSON cannot contain non-finite values")
        return _canonical_float(value)
    if isinstance(value, Mapping):
        return {key: _normalize_json_numbers(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_normalize_json_numbers(item) for item in value]
    return value


def _write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(
            _normalize_json_numbers(payload),
            ensure_ascii=False,
            indent=2,
            allow_nan=False,
        ) + "\n",
        encoding="utf-8",
    )


def _write_tsv(path: Path, rows: Sequence[Mapping[str, Any]], fields: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(fields), delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: _format(row.get(field)) for field in fields})


def _load_config(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    required = {
        "schema_version", "model_id", "model_path", "expected_model_sha256",
        "biomass_reaction_id",
        "task_bindings_path", "conditions", "baseline_condition_id",
        "essentiality_condition_ids", "robustness_axes", "source_screens",
        "products", "external_evidence",
    }
    missing = required - set(payload)
    if missing:
        raise ValueError(f"Benchmark config missing fields: {sorted(missing)}")
    if payload["schema_version"] != SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported benchmark config schema: {payload['schema_version']}"
        )
    expected_model_hash = str(payload["expected_model_sha256"])
    if len(expected_model_hash) != 64 or any(
        character not in "0123456789abcdef" for character in expected_model_hash.lower()
    ):
        raise ValueError("expected_model_sha256 must be a 64-character SHA-256")
    for index, item in enumerate(payload["external_evidence"]):
        label = str(item.get("evidence_id", index))
        status_field = item.get("status_field")
        if not isinstance(status_field, str) or not status_field.strip():
            raise ValueError(f"External evidence {label} must declare status_field")
        accepted_statuses = item.get("accepted_reported_statuses")
        if not isinstance(accepted_statuses, list) or not accepted_statuses:
            raise ValueError(
                f"External evidence {label} accepted_reported_statuses must be a "
                "non-empty JSON array"
            )
        for accepted_status in accepted_statuses:
            supported_scalar = isinstance(accepted_status, (str, int, float, bool))
            if (
                not supported_scalar
                or isinstance(accepted_status, str) and not accepted_status.strip()
                or isinstance(accepted_status, float) and not math.isfinite(accepted_status)
            ):
                raise ValueError(
                    f"External evidence {label} accepted_reported_statuses "
                    "contains an unsupported value"
                )
        if not item.get("model_hash_field") and not item.get("expected_artifact_sha256"):
            raise ValueError(
                f"External evidence {label} must bind model_hash_field or "
                "expected_artifact_sha256"
            )
        expected_artifact_hash = item.get("expected_artifact_sha256")
        if expected_artifact_hash and (
            len(str(expected_artifact_hash)) != 64
            or any(
                character not in "0123456789abcdef"
                for character in str(expected_artifact_hash).lower()
            )
        ):
            raise ValueError(
                f"External evidence {label} expected_artifact_sha256 is invalid"
            )
    return payload


def _resolve(root: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root / path


def _condition_map(config: Mapping[str, Any], root: Path) -> dict[str, dict[str, Any]]:
    bindings = {
        row["task_id"]: row
        for row in read_tsv(_resolve(root, str(config["task_bindings_path"])))
    }
    conditions: dict[str, dict[str, Any]] = {}
    for item in config["conditions"]:
        condition_id = str(item["condition_id"])
        task_id = str(item["task_id"])
        if condition_id in conditions:
            raise ValueError(f"Duplicate condition_id: {condition_id}")
        if task_id not in bindings:
            raise ValueError(f"Unknown task binding: {task_id}")
        binding = bindings[task_id]
        if binding.get("mapping_status") != "ready":
            raise ValueError(f"Condition binding is not ready: {task_id}")
        conditions[condition_id] = {
            "condition_id": condition_id,
            "task_id": task_id,
            "condition_bounds": binding["condition_bounds"],
            "interpretation": str(item.get("interpretation", "connectivity_smoke")),
        }
    baseline = str(config["baseline_condition_id"])
    if baseline not in conditions:
        raise ValueError(f"Unknown baseline condition: {baseline}")
    return conditions


def _configure_condition(model: Any, condition: Mapping[str, Any], biomass_id: str) -> None:
    close_all_uptake(model)
    apply_condition_bounds(model, str(condition["condition_bounds"]))
    model.objective = model.reactions.get_by_id(biomass_id)


def _safe_growth(model: Any) -> tuple[float, str]:
    solution = model.optimize()
    if solution.status != "optimal":
        return 0.0, solution.status
    value = _finite(solution.objective_value)
    return (
        0.0 if value is None or abs(value) <= FLUX_TOLERANCE else value
    ), solution.status


def _deletion_class(ratio: float, essential: float, severe: float) -> str:
    if ratio < essential:
        return "essential"
    if ratio < severe:
        return "severe_fitness_defect"
    if ratio < 0.99:
        return "fitness_effect"
    return "no_material_effect"


def _ensure_demand(model: Any, metabolite_id: str, prefix: str) -> Any:
    from cobra import Reaction

    metabolite = model.metabolites.get_by_id(metabolite_id)
    safe = "".join(character if character.isalnum() else "_" for character in metabolite_id)
    reaction_id = f"{prefix}_{safe}"
    if reaction_id in model.reactions:
        return model.reactions.get_by_id(reaction_id)
    reaction = Reaction(reaction_id)
    reaction.bounds = (0.0, 1000.0)
    reaction.add_metabolites({metabolite: -1.0})
    model.add_reactions([reaction])
    return reaction


def _close_exchange_uptake(model: Any, reaction_id: str) -> None:
    reaction = model.reactions.get_by_id(reaction_id)
    coefficients = list(reaction.metabolites.values())
    if len(coefficients) != 1:
        raise ValueError(f"Ambiguous exchange chemistry: {reaction_id}")
    if coefficients[0] < 0:
        reaction.lower_bound = max(0.0, reaction.lower_bound)
    elif coefficients[0] > 0:
        reaction.upper_bound = min(0.0, reaction.upper_bound)
    else:
        raise ValueError(f"Zero exchange coefficient: {reaction_id}")


def model_inventory(model: Any) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    boundary_ids = {reaction.id for reaction in model.boundary}
    internal = [reaction for reaction in model.reactions if reaction.id not in boundary_ids]
    gpr_reactions = [reaction for reaction in internal if reaction.gene_reaction_rule.strip()]
    formula_known = [metabolite for metabolite in model.metabolites if metabolite.formula]
    charge_known = [metabolite for metabolite in model.metabolites if metabolite.charge is not None]
    annotation_rows: list[dict[str, Any]] = []
    for entity_type, entities in (
        ("reaction", model.reactions),
        ("metabolite", model.metabolites),
        ("gene", model.genes),
    ):
        for entity in entities:
            annotation_rows.append({
                "entity_type": entity_type,
                "entity_id": entity.id,
                "has_name": bool(getattr(entity, "name", "")),
                "annotation_namespace_count": len(getattr(entity, "annotation", {})),
                "annotation_namespaces": ";".join(sorted(getattr(entity, "annotation", {}))),
            })
    inventory = {
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
        "compartments": len(model.compartments),
        "boundary_reactions": len(model.boundary),
        "exchange_reactions": len(model.exchanges),
        "demand_reactions": len(model.demands),
        "sink_reactions": len(model.sinks),
        "internal_reactions": len(internal),
        "internal_reactions_with_gpr": len(gpr_reactions),
        "internal_gpr_coverage": len(gpr_reactions) / len(internal) if internal else 0.0,
        "metabolites_with_formula": len(formula_known),
        "metabolite_formula_coverage": len(formula_known) / len(model.metabolites),
        "metabolites_with_charge": len(charge_known),
        "metabolite_charge_coverage": len(charge_known) / len(model.metabolites),
        "reaction_annotation_coverage": sum(
            bool(reaction.annotation) for reaction in model.reactions
        ) / len(model.reactions),
        "metabolite_annotation_coverage": sum(
            bool(metabolite.annotation) for metabolite in model.metabolites
        ) / len(model.metabolites),
        "gene_annotation_coverage": sum(bool(gene.annotation) for gene in model.genes)
        / len(model.genes),
    }
    return inventory, annotation_rows


def mass_charge_audit(model: Any, pseudo_ids: set[str]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    boundary_ids = {reaction.id for reaction in model.boundary}
    rows: list[dict[str, Any]] = []
    for reaction in model.reactions:
        reasons: list[str] = []
        if reaction.id in boundary_ids:
            reasons.append("boundary")
        if reaction.id in pseudo_ids or reaction.id.lower().startswith("biomass"):
            reasons.append("pseudo_or_biomass")
        missing_formula = sorted(
            metabolite.id for metabolite in reaction.metabolites if not metabolite.formula
        )
        missing_charge = sorted(
            metabolite.id
            for metabolite in reaction.metabolites
            if metabolite.charge is None
        )
        if missing_formula:
            reasons.append("missing_formula")
        if missing_charge:
            reasons.append("missing_charge")
        abstract_formula = sorted(
            metabolite.id
            for metabolite in reaction.metabolites
            if metabolite.formula and "R" in metabolite.formula
        )
        if abstract_formula:
            reasons.append("abstract_R_group")
        imbalance: dict[str, float] = {}
        if not reasons:
            imbalance = {
                str(key): float(value)
                for key, value in reaction.check_mass_balance().items()
                if abs(float(value)) > STOICHIOMETRIC_TOLERANCE
            }
        active = reaction.bounds != (0.0, 0.0)
        status = (
            "NOT_CHECKABLE" if reasons else
            ("PASS" if not imbalance else ("FAIL_ACTIVE" if active else "FAIL_INACTIVE"))
        )
        rows.append({
            "reaction_id": reaction.id,
            "status": status,
            "active_bounds": active,
            "exclusion_reasons": ";".join(reasons),
            "missing_formula_metabolites": ";".join(missing_formula),
            "missing_charge_metabolites": ";".join(missing_charge),
            "imbalance_json": json.dumps(imbalance, sort_keys=True, separators=(",", ":")),
        })
    summary = {
        "checkable_reaction_count": sum(row["status"] != "NOT_CHECKABLE" for row in rows),
        "balanced_reaction_count": sum(row["status"] == "PASS" for row in rows),
        "unbalanced_reaction_count": sum(row["status"].startswith("FAIL") for row in rows),
        "active_unbalanced_reaction_count": sum(row["status"] == "FAIL_ACTIVE" for row in rows),
        "inactive_unbalanced_reaction_count": sum(row["status"] == "FAIL_INACTIVE" for row in rows),
        "not_checkable_reaction_count": sum(row["status"] == "NOT_CHECKABLE" for row in rows),
    }
    return summary, rows


def growth_conditions(
    model: Any,
    conditions: Mapping[str, Mapping[str, Any]],
    biomass_id: str,
) -> list[dict[str, Any]]:
    rows = []
    for condition_id in sorted(conditions):
        condition = conditions[condition_id]
        with model:
            _configure_condition(model, condition, biomass_id)
            growth, status = _safe_growth(model)
        rows.append({
            "condition_id": condition_id,
            "task_id": condition["task_id"],
            "solver_status": status,
            "growth_flux": growth,
            "growth_positive": growth > FLUX_TOLERANCE,
            "interpretation": condition["interpretation"],
        })
    return rows


def robustness_analysis(
    model: Any,
    condition: Mapping[str, Any],
    biomass_id: str,
    axes: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for axis in axes:
        reaction_id = str(axis["exchange_reaction_id"])
        for uptake in axis["uptake_values"]:
            with model:
                _configure_condition(model, condition, biomass_id)
                reaction = model.reactions.get_by_id(reaction_id)
                coefficients = list(reaction.metabolites.values())
                if len(coefficients) != 1 or coefficients[0] >= 0:
                    raise ValueError(
                        f"Robustness axes require a negative-coefficient exchange: {reaction_id}"
                    )
                reaction.lower_bound = -float(uptake)
                growth, status = _safe_growth(model)
            rows.append({
                "axis_id": axis["axis_id"],
                "exchange_reaction_id": reaction_id,
                "uptake_limit": float(uptake),
                "solver_status": status,
                "growth_flux": growth,
            })
    return rows


def source_screen(
    model: Any,
    condition: Mapping[str, Any],
    biomass_id: str,
    screens: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for screen in screens:
        replaced = str(screen["replace_exchange_reaction_id"])
        for source in screen["sources"]:
            source_id = str(source["exchange_reaction_id"])
            with model:
                _configure_condition(model, condition, biomass_id)
                _close_exchange_uptake(model, replaced)
                reaction = model.reactions.get_by_id(source_id)
                coefficients = list(reaction.metabolites.values())
                if len(coefficients) != 1 or coefficients[0] >= 0:
                    raise ValueError(f"Source screen requires conventional exchange: {source_id}")
                reaction.lower_bound = -float(source["uptake_limit"])
                solution = model.optimize()
                status = solution.status
                objective = _finite(solution.objective_value) if status == "optimal" else None
                growth = (
                    0.0
                    if objective is None or objective <= FLUX_TOLERANCE
                    else objective
                )
                source_flux = (
                    -float(solution.fluxes[source_id])
                    if status == "optimal" else None
                )
            rows.append({
                "screen_id": screen["screen_id"],
                "source_id": source["source_id"],
                "exchange_reaction_id": source_id,
                "uptake_limit": float(source["uptake_limit"]),
                "normalization_basis": source.get("normalization_basis", "configured_flux_cap"),
                "solver_status": status,
                "growth_flux": growth,
                "growth_positive": growth > FLUX_TOLERANCE,
                "source_uptake_flux": source_flux,
                "source_used": (
                    source_flux is not None and source_flux > FLUX_TOLERANCE
                ),
                "supports_growth": (
                    growth > FLUX_TOLERANCE
                    and source_flux is not None
                    and source_flux > FLUX_TOLERANCE
                ),
            })
    return rows


def biomass_precursor_analysis(
    model: Any,
    condition: Mapping[str, Any],
    biomass_id: str,
) -> list[dict[str, Any]]:
    biomass = model.reactions.get_by_id(biomass_id)
    precursors = sorted(
        (
            (metabolite, -float(coefficient))
            for metabolite, coefficient in biomass.metabolites.items()
            if coefficient < 0
        ),
        key=lambda item: item[0].id,
    )
    rows: list[dict[str, Any]] = []
    for metabolite, coefficient in precursors:
        with model:
            _configure_condition(model, condition, biomass_id)
            demand = _ensure_demand(model, metabolite.id, "BENCH_DM")
            model.objective = demand
            solution = model.optimize()
            value = _finite(solution.objective_value) if solution.status == "optimal" else None
        rows.append({
            "metabolite_id": metabolite.id,
            "metabolite_name": metabolite.name,
            "biomass_coefficient": coefficient,
            "solver_status": solution.status,
            "maximum_demand_flux": value,
            "producible": value is not None and value > FLUX_TOLERANCE,
        })
    return rows


def deletion_analyses(
    model: Any,
    conditions: Mapping[str, Mapping[str, Any]],
    condition_ids: Sequence[str],
    biomass_id: str,
    essential_ratio: float,
    severe_ratio: float,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    gene_rows: list[dict[str, Any]] = []
    reaction_rows: list[dict[str, Any]] = []
    for condition_id in condition_ids:
        condition = conditions[condition_id]
        with model:
            _configure_condition(model, condition, biomass_id)
            wild_type, _ = _safe_growth(model)
            if wild_type <= FLUX_TOLERANCE:
                raise ValueError(f"Essentiality condition does not grow: {condition_id}")
            # COBRApy's convenience deletion functions construct an unordered
            # set of knockouts.  A fixed ID order avoids hash-seed-dependent LP
            # basis histories and makes the benchmark byte-reproducible.
            for gene_id in sorted(gene.id for gene in model.genes):
                with model:
                    model.genes.get_by_id(gene_id).knock_out()
                    growth, status = _safe_growth(model)
                ratio = growth / wild_type
                gene_rows.append({
                    "condition_id": condition_id,
                    "gene_ids": gene_id,
                    "solver_status": status,
                    "wild_type_growth": wild_type,
                    "knockout_growth": growth,
                    "growth_ratio": ratio,
                    "classification": _deletion_class(ratio, essential_ratio, severe_ratio),
                })
            for reaction_id in sorted(reaction.id for reaction in model.reactions):
                with model:
                    model.reactions.get_by_id(reaction_id).knock_out()
                    growth, status = _safe_growth(model)
                ratio = growth / wild_type
                reaction_rows.append({
                    "condition_id": condition_id,
                    "reaction_ids": reaction_id,
                    "solver_status": status,
                    "wild_type_growth": wild_type,
                    "knockout_growth": growth,
                    "growth_ratio": ratio,
                    "classification": _deletion_class(ratio, essential_ratio, severe_ratio),
                })
    return gene_rows, reaction_rows


def targeted_synthetic_lethals(
    model: Any,
    condition: Mapping[str, Any],
    biomass_id: str,
    single_gene_rows: Sequence[Mapping[str, Any]],
    condition_id: str,
    essential_ratio: float,
    severe_ratio: float,
    maximum_genes_per_reaction: int,
) -> list[dict[str, Any]]:
    single_ratio = {
        str(row["gene_ids"]): float(row["growth_ratio"])
        for row in single_gene_rows
        if row["condition_id"] == condition_id
    }
    candidates: set[tuple[str, str]] = set()
    for reaction in model.reactions:
        genes = sorted(gene.id for gene in reaction.genes)
        if 2 <= len(genes) <= maximum_genes_per_reaction:
            candidates.update(itertools.combinations(genes, 2))
    rows: list[dict[str, Any]] = []
    with model:
        _configure_condition(model, condition, biomass_id)
        wild_type, _ = _safe_growth(model)
    for gene_a, gene_b in sorted(candidates):
        ratio_a = single_ratio.get(gene_a, 0.0)
        ratio_b = single_ratio.get(gene_b, 0.0)
        if min(ratio_a, ratio_b) < severe_ratio:
            continue
        with model:
            _configure_condition(model, condition, biomass_id)
            model.genes.get_by_id(gene_a).knock_out()
            model.genes.get_by_id(gene_b).knock_out()
            growth, status = _safe_growth(model)
        ratio = growth / wild_type
        rows.append({
            "condition_id": condition_id,
            "gene_a": gene_a,
            "gene_b": gene_b,
            "single_ratio_a": ratio_a,
            "single_ratio_b": ratio_b,
            "double_knockout_growth": growth,
            "double_growth_ratio": ratio,
            "solver_status": status,
            "synthetic_lethal": ratio < essential_ratio,
            "screen_scope": "gene_pairs_co_occurring_in_reactions_with_configured_size_cap",
        })
    return rows


def flux_solution_space(
    model: Any,
    condition: Mapping[str, Any],
    biomass_id: str,
    fractions: Sequence[float],
) -> tuple[
    dict[str, Any], list[dict[str, Any]], list[dict[str, Any]],
    list[dict[str, Any]], list[dict[str, Any]],
]:
    from cobra.flux_analysis import (
        find_blocked_reactions,
        flux_variability_analysis,
        pfba,
    )

    with model:
        _configure_condition(model, condition, biomass_id)
        fba = model.optimize()
        if fba.status != "optimal":
            raise ValueError("Baseline FBA is not optimal")
        parsimonious = pfba(model)
        fva_frames = {
            float(fraction): flux_variability_analysis(
                model, fraction_of_optimum=float(fraction), processes=1
            )
            for fraction in fractions
        }
        condition_blocked = set(find_blocked_reactions(model, open_exchanges=False, processes=1))
    with model:
        open_blocked = set(find_blocked_reactions(model, open_exchanges=True, processes=1))

    flux_rows = []
    for reaction in model.reactions:
        flux_rows.append({
            "reaction_id": reaction.id,
            "fba_flux": _finite(fba.fluxes[reaction.id]),
            "pfba_flux": _finite(parsimonious.fluxes[reaction.id]),
            "reduced_cost": _finite(fba.reduced_costs[reaction.id]),
            "active_fba": abs(float(fba.fluxes[reaction.id])) > FLUX_TOLERANCE,
            "active_pfba": abs(float(parsimonious.fluxes[reaction.id])) > FLUX_TOLERANCE,
        })
    shadow_rows = [
        {
            "metabolite_id": metabolite.id,
            "shadow_price": _finite(fba.shadow_prices[metabolite.id]),
        }
        for metabolite in model.metabolites
    ]
    fva_rows = []
    for fraction, frame in sorted(fva_frames.items()):
        for reaction_id, row in frame.iterrows():
            minimum = float(row["minimum"])
            maximum = float(row["maximum"])
            fva_rows.append({
                "fraction_of_optimum": fraction,
                "reaction_id": reaction_id,
                "minimum": minimum,
                "maximum": maximum,
                "span": maximum - minimum,
                "can_be_zero": (
                    minimum <= FLUX_TOLERANCE and maximum >= -FLUX_TOLERANCE
                ),
            })
    blocked_rows = [
        {
            "reaction_id": reaction.id,
            "blocked_in_baseline_condition": reaction.id in condition_blocked,
            "blocked_with_open_exchanges": reaction.id in open_blocked,
            "zero_bounds": reaction.bounds == (0.0, 0.0),
        }
        for reaction in model.reactions
    ]
    summary = {
        "fba_objective": _finite(fba.objective_value),
        "pfba_objective": _finite(parsimonious.objective_value),
        "fba_active_reactions": sum(row["active_fba"] for row in flux_rows),
        "pfba_active_reactions": sum(row["active_pfba"] for row in flux_rows),
        "pfba_total_absolute_flux": sum(abs(float(row["pfba_flux"] or 0.0)) for row in flux_rows),
        "condition_blocked_reactions": len(condition_blocked),
        "open_exchange_blocked_reactions": len(open_blocked),
        "fva_fractions": sorted(float(item) for item in fractions),
    }
    return summary, flux_rows, shadow_rows, fva_rows, blocked_rows


def product_analysis(
    model: Any,
    condition: Mapping[str, Any],
    biomass_id: str,
    products: Sequence[Mapping[str, Any]],
    growth_fractions: Sequence[float],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    product_rows: list[dict[str, Any]] = []
    envelope_rows: list[dict[str, Any]] = []
    dependency_rows: list[dict[str, Any]] = []
    for product in products:
        product_id = str(product["product_id"])
        with model:
            _configure_condition(model, condition, biomass_id)
            for exchange_id in product.get("forbidden_uptake_ids", []):
                _close_exchange_uptake(model, str(exchange_id))
            if product["target_type"] == "exchange":
                target = model.reactions.get_by_id(str(product["target_id"]))
            elif product["target_type"] == "metabolite":
                target = _ensure_demand(model, str(product["target_id"]), "BENCH_PRODUCT")
            else:
                raise ValueError(f"Unsupported product target_type: {product['target_type']}")
            model.objective = model.reactions.get_by_id(biomass_id)
            maximum_growth, growth_status = _safe_growth(model)
            model.objective = target
            maximum_solution = model.optimize()
            maximum_product = (
                _finite(maximum_solution.objective_value)
                if maximum_solution.status == "optimal" else None
            )
            carbon_yield = None
            carbon_source = product.get("carbon_source_exchange_id")
            carbon_atoms = product.get("carbon_atoms")
            source_carbon_atoms = product.get("carbon_source_atoms")
            if (
                maximum_product is not None and carbon_source and carbon_atoms
                and source_carbon_atoms and maximum_solution.status == "optimal"
            ):
                uptake = -float(maximum_solution.fluxes[str(carbon_source)])
                if uptake > FLUX_TOLERANCE:
                    carbon_yield = (
                        float(carbon_atoms) * maximum_product
                        / (float(source_carbon_atoms) * uptake)
                    )
            product_rows.append({
                "product_id": product_id,
                "target_type": product["target_type"],
                "target_id": product["target_id"],
                "growth_solver_status": growth_status,
                "maximum_growth": maximum_growth,
                "product_solver_status": maximum_solution.status,
                "maximum_product_flux": maximum_product,
                "theoretical_carbon_yield": carbon_yield,
                "experimentally_calibrated": False,
            })

            for fraction in growth_fractions:
                with model:
                    biomass = model.reactions.get_by_id(biomass_id)
                    biomass.lower_bound = float(fraction) * maximum_growth
                    model.objective = target
                    model.objective_direction = "max"
                    maximum = model.optimize()
                    maximum_flux = (
                        _finite(maximum.objective_value)
                        if maximum.status == "optimal" else None
                    )
                    model.objective_direction = "min"
                    minimum = model.optimize()
                    minimum_flux = (
                        _finite(minimum.objective_value)
                        if minimum.status == "optimal" else None
                    )
                envelope_rows.append({
                    "product_id": product_id,
                    "growth_fraction": float(fraction),
                    "minimum_growth_flux": float(fraction) * maximum_growth,
                    "minimum_product_flux": minimum_flux,
                    "maximum_product_flux": maximum_flux,
                    "minimum_solver_status": minimum.status,
                    "maximum_solver_status": maximum.status,
                })

            if bool(product.get("run_gene_dependency", False)):
                model.objective_direction = "max"
                if maximum_product is None or maximum_product <= FLUX_TOLERANCE:
                    raise ValueError(f"Product gene dependency has zero baseline: {product_id}")
                for gene_id in sorted(gene.id for gene in model.genes):
                    with model:
                        model.genes.get_by_id(gene_id).knock_out()
                        value, status = _safe_growth(model)
                    dependency_rows.append({
                        "product_id": product_id,
                        "gene_ids": gene_id,
                        "solver_status": status,
                        "wild_type_product_flux": maximum_product,
                        "knockout_product_flux": value,
                        "product_flux_ratio": value / maximum_product,
                        "product_essential": value / maximum_product < 0.01,
                    })
    return product_rows, envelope_rows, dependency_rows


def external_evidence(
    config: Mapping[str, Any], root: Path, model_sha256: str
) -> list[dict[str, Any]]:
    rows = []
    for item in config["external_evidence"]:
        path = _resolve(root, str(item["path"]))
        exists = path.is_file()
        payload: dict[str, Any] = {}
        if exists and path.suffix == ".json":
            payload = json.loads(path.read_text(encoding="utf-8"))
        artifact_sha256 = _sha256(path) if exists else ""
        model_hash_field = item.get("model_hash_field")
        observed_hash = (
            payload.get(str(model_hash_field)) if model_hash_field else None
        )
        identity = (
            observed_hash == model_sha256 if model_hash_field else None
        )
        expected_artifact_sha256 = item.get("expected_artifact_sha256")
        artifact_hash_matches = (
            artifact_sha256 == str(expected_artifact_sha256)
            if expected_artifact_sha256 else None
        )
        status_field = str(item["status_field"])
        status_field_present = status_field in payload
        reported_status = payload[status_field] if status_field_present else None
        status_accepted = status_field_present and any(
            type(reported_status) is type(accepted_status)
            and reported_status == accepted_status
            for accepted_status in item["accepted_reported_statuses"]
        )
        identity_bound = (
            (identity is True if model_hash_field else True)
            and (artifact_hash_matches is True if expected_artifact_sha256 else True)
            and bool(model_hash_field or expected_artifact_sha256)
        )
        rows.append({
            "evidence_id": item["evidence_id"],
            "path": path.relative_to(root).as_posix() if path.is_relative_to(root) else str(path),
            "exists": exists,
            "artifact_sha256": artifact_sha256,
            "expected_artifact_sha256": expected_artifact_sha256 or "",
            "artifact_hash_matches": artifact_hash_matches,
            "model_identity_matches": identity,
            "status_field_present": status_field_present,
            "reported_status": reported_status,
            "status_accepted": status_accepted,
            "identity_bound": identity_bound,
            "interpretation": item.get("interpretation", ""),
        })
    return rows


def build_checklist(
    *,
    inventory: Mapping[str, Any],
    mass_charge: Mapping[str, Any],
    flux_summary: Mapping[str, Any],
    growth_rows: Sequence[Mapping[str, Any]],
    precursor_rows: Sequence[Mapping[str, Any]],
    gene_rows: Sequence[Mapping[str, Any]],
    reaction_rows: Sequence[Mapping[str, Any]],
    product_rows: Sequence[Mapping[str, Any]],
    synthetic_rows: Sequence[Mapping[str, Any]],
    evidence_rows: Sequence[Mapping[str, Any]],
    experimental_validation_available: bool,
) -> list[dict[str, Any]]:
    evidence_by_id = {row["evidence_id"]: row for row in evidence_rows}

    def external_status(identifier: str) -> str:
        row = evidence_by_id.get(identifier)
        if (
            not row or not row["exists"]
            or row["identity_bound"] is not True
            or row["model_identity_matches"] is False
            or row["artifact_hash_matches"] is False
            or row["status_accepted"] is False
        ):
            return "FAIL"
        return "PASS"

    items = [
        ("NP40", "Model and stoichiometric matrix load", "PASS", f"{inventory['reactions']} reactions"),
        ("NP41", "Biomass objective is feasible", "PASS" if float(flux_summary["fba_objective"] or 0) > FLUX_TOLERANCE else "FAIL", str(flux_summary["fba_objective"])),
        ("NP42", "Finite condition constraints recorded", "PASS", f"{len(growth_rows)} conditions"),
        ("NP43", "Mass and charge audit", "PASS" if mass_charge["unbalanced_reaction_count"] == 0 else "WARN", f"checkable={mass_charge['checkable_reaction_count']}; active_unbalanced={mass_charge['active_unbalanced_reaction_count']}; inactive_unbalanced={mass_charge['inactive_unbalanced_reaction_count']}"),
        ("NP45", "Dead-end and blocked-reaction diagnostics", "PASS", f"open_exchange_blocked={flux_summary['open_exchange_blocked_reactions']}"),
        ("NP51", "Stoichiometric and energy-cycle diagnostics", external_status("energy_cycle"), "model/artifact-hash-bound external QA"),
        ("NP60", "Every direct biomass precursor is producible", "PASS" if all(row["producible"] for row in precursor_rows) else "FAIL", f"{sum(row['producible'] for row in precursor_rows)}/{len(precursor_rows)}"),
        ("NP_BIOMASS", "Organism-specific biomass composition", "NOT_VALIDATED", "v0.2 biomass is a documented reference-derived provisional objective"),
        ("NP_GAM_NGAM", "Organism-specific GAM and NGAM calibration", "NOT_VALIDATED", "maintenance values have not been fitted to HX308 chemostat or batch data"),
        ("NP68", "Known product synthesis/secretion", "PASS" if all(float(row["maximum_product_flux"] or 0) > FLUX_TOLERANCE for row in product_rows) else "FAIL", f"{len(product_rows)} configured products"),
        ("NP76", "Blocked reactions under condition and open exchanges", "PASS", "both contexts reported"),
        ("NP79", "Single-gene deletion", "PASS", f"{len(gene_rows)} condition-gene rows"),
        ("NP89", "Reduced costs and shadow prices", "PASS", "FBA dual outputs recorded"),
        ("NP93", "Single-reaction deletion", "PASS", f"{len(reaction_rows)} condition-reaction rows"),
        ("MODERN_SBML", "SBML Level 3 FBC and round-trip", external_status("sbml_roundtrip"), "model/artifact-hash-bound external QA"),
        ("MODERN_MEMOTE", "MEMOTE standardized test suite", external_status("memote"), "model/artifact-hash-bound external QA"),
        ("MODERN_TASKS", "Organism-specific metabolic tasks", external_status("metabolic_tasks"), "model/artifact-hash-bound external QA"),
        ("MODERN_FVA", "FVA and alternate-optimum ranges", "PASS", f"fractions={flux_summary['fva_fractions']}"),
        ("MODERN_PFBA", "Parsimonious FBA", "PASS", f"active={flux_summary['pfba_active_reactions']}"),
        ("MODERN_ROBUSTNESS", "Nutrient and oxygen robustness", "PASS", "configured axes completed"),
        ("MODERN_DOUBLE_KO", "Targeted double-gene synthetic-lethal screen", "PASS", f"evaluated={len(synthetic_rows)}"),
        ("MODERN_EXPERIMENT", "Experimental phenotype agreement", "PASS" if experimental_validation_available else "NOT_AVAILABLE", "No experimental accuracy is inferred from in-silico feasibility"),
        ("MODERN_EC", "Enzyme-constrained calibration", "NOT_APPLICABLE", "Base GSMM benchmark; ecGEM is a separate model class"),
    ]
    return [
        {"check_id": check_id, "check": check, "status": status, "evidence": evidence}
        for check_id, check, status, evidence in items
    ]


def _render_readme(summary: Mapping[str, Any], checklist: Sequence[Mapping[str, Any]]) -> str:
    inventory = summary["inventory"]
    essential = summary["essentiality"]
    products = summary["products"]
    checklist_counts: dict[str, int] = {}
    for row in checklist:
        checklist_counts[row["status"]] = checklist_counts.get(row["status"], 0) + 1
    product_lines = "\n".join(
        f"| {row['product_id']} | {_format(row['maximum_product_flux'])} | "
        f"{_format(row['theoretical_carbon_yield'])} | no |"
        for row in products
    )
    return f"""# {summary['model_id']} standard post-build benchmark

This directory is generated by `scripts/run_standard_gsmm_benchmark.py` from
the exact model SHA-256 `{summary['model_sha256']}`.  It is a reproducible
in-silico benchmark, not an experimental validation report.

## Outcome

- Run status: `{summary['run_status']}`
- Model size: {inventory['reactions']} reactions / {inventory['metabolites']} metabolites / {inventory['genes']} genes
- Baseline growth: `{_format(summary['flux_solution_space']['fba_objective'])}`
- Strict essential genes: {essential['strict_essential_gene_count']} in `{essential['reported_condition_id']}`
- Strict essential reactions: {essential['strict_essential_reaction_count']} in `{essential['reported_condition_id']}`
- Checklist: {json.dumps(checklist_counts, sort_keys=True)}

## Configured products

| Product | Maximum flux | Theoretical carbon yield | Experimentally calibrated |
| --- | ---: | ---: | --- |
{product_lines}

Fluxes and yields use the configured finite exchange bounds. They must not be
reported as measured titres, rates or yields. `NOT_AVAILABLE` means that the
corresponding experimental dataset was not supplied; it is not treated as a
model failure or silently converted into a pass.

## Reproduce

```bash
PYTHONPATH=src .venv/modeling/bin/python scripts/run_standard_gsmm_benchmark.py \\
  --config {summary['config_path']} \\
  --output {summary['output_path']}
```

See `docs/protocols/gsmm-postbuild-standard-benchmark.md` for the normative
checklist, interpretation rules and cross-model comparison contract.
"""


def run_benchmark(config_path: Path, output_dir: Path, repo_root: Path) -> dict[str, Any]:
    import cobra

    config = _load_config(config_path)
    model_path = _resolve(repo_root, str(config["model_path"]))
    model_sha256 = _sha256(model_path)
    expected_hash = str(config["expected_model_sha256"])
    if expected_hash != model_sha256:
        raise ValueError(
            f"Model hash mismatch: expected {expected_hash}, observed {model_sha256}"
        )
    evidence_rows = external_evidence(config, repo_root, model_sha256)
    invalid_evidence = [
        row["evidence_id"] for row in evidence_rows
        if (
            not row["exists"]
            or row["identity_bound"] is not True
            or row["model_identity_matches"] is False
            or row["artifact_hash_matches"] is False
            or row["status_accepted"] is False
        )
    ]
    if invalid_evidence:
        raise ValueError(
            "External evidence preflight failed: " + ",".join(invalid_evidence)
        )
    model = cobra.io.read_sbml_model(str(model_path))
    biomass_id = str(config["biomass_reaction_id"])
    model.reactions.get_by_id(biomass_id)
    conditions = _condition_map(config, repo_root)
    baseline_id = str(config["baseline_condition_id"])
    baseline = conditions[baseline_id]
    thresholds = config.get("thresholds", {})
    essential_ratio = float(thresholds.get("essential_growth_ratio", 0.01))
    severe_ratio = float(thresholds.get("severe_growth_ratio", 0.5))

    inventory, annotation_rows = model_inventory(model)
    mass_summary, mass_rows = mass_charge_audit(
        model, set(str(item) for item in config.get("pseudo_reaction_ids", []))
    )
    growth_rows = growth_conditions(model, conditions, biomass_id)
    robustness_rows = robustness_analysis(
        model, baseline, biomass_id, config["robustness_axes"]
    )
    source_rows = source_screen(model, baseline, biomass_id, config["source_screens"])
    precursor_rows = biomass_precursor_analysis(model, baseline, biomass_id)
    gene_rows, reaction_rows = deletion_analyses(
        model, conditions, config["essentiality_condition_ids"], biomass_id,
        essential_ratio, severe_ratio,
    )
    synthetic_rows = targeted_synthetic_lethals(
        model, baseline, biomass_id, gene_rows, baseline_id, essential_ratio,
        severe_ratio, int(config.get("synthetic_lethal_max_genes_per_reaction", 20)),
    )
    (
        flux_summary, flux_rows, shadow_rows, fva_rows, blocked_rows,
    ) = flux_solution_space(
        model, baseline, biomass_id,
        [float(item) for item in config.get("fva_fractions", [1.0, 0.9])],
    )
    product_rows, envelope_rows, dependency_rows = product_analysis(
        model, baseline, biomass_id, config["products"],
        [float(item) for item in config.get("production_growth_fractions", [0, 0.25, 0.5, 0.75, 0.9, 1.0])],
    )
    experimental_available = bool(config.get("experimental_validation", {}).get("available", False))
    checklist = build_checklist(
        inventory=inventory, mass_charge=mass_summary, flux_summary=flux_summary,
        growth_rows=growth_rows, precursor_rows=precursor_rows,
        gene_rows=gene_rows, reaction_rows=reaction_rows,
        product_rows=product_rows, synthetic_rows=synthetic_rows,
        evidence_rows=evidence_rows,
        experimental_validation_available=experimental_available,
    )
    reported_condition = str(config.get("reported_essentiality_condition_id", baseline_id))
    strict_genes = sum(
        row["condition_id"] == reported_condition and row["classification"] == "essential"
        for row in gene_rows
    )
    strict_reactions = sum(
        row["condition_id"] == reported_condition and row["classification"] == "essential"
        for row in reaction_rows
    )
    hard_failures = [row["check_id"] for row in checklist if row["status"] == "FAIL"]
    summary: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_status": "FAIL" if hard_failures else "COMPLETED_WITH_DECLARED_LIMITATIONS",
        "hard_failure_check_ids": hard_failures,
        "model_id": config["model_id"],
        "model_path": model_path.relative_to(repo_root).as_posix(),
        "model_sha256": model_sha256,
        "config_path": config_path.relative_to(repo_root).as_posix(),
        "config_sha256": _sha256(config_path),
        "output_path": output_dir.relative_to(repo_root).as_posix(),
        "versions": {
            "python": platform.python_version(),
            "cobra": cobra.__version__,
            "solver": str(model.solver.interface.__name__),
        },
        "inventory": inventory,
        "mass_charge": mass_summary,
        "flux_solution_space": flux_summary,
        "growth_conditions": {
            "tested": len(growth_rows),
            "growth_positive": sum(row["growth_positive"] for row in growth_rows),
        },
        "essentiality": {
            "reported_condition_id": reported_condition,
            "essential_growth_ratio": essential_ratio,
            "severe_growth_ratio": severe_ratio,
            "strict_essential_gene_count": strict_genes,
            "strict_essential_reaction_count": strict_reactions,
            "gene_condition_rows": len(gene_rows),
            "reaction_condition_rows": len(reaction_rows),
            "synthetic_pair_rows": len(synthetic_rows),
            "synthetic_lethal_pair_count": sum(row["synthetic_lethal"] for row in synthetic_rows),
        },
        "products": product_rows,
        "product_gene_dependencies": {
            product_id: {
                "tested_genes": sum(row["product_id"] == product_id for row in dependency_rows),
                "product_essential_genes": sum(
                    row["product_id"] == product_id and row["product_essential"]
                    for row in dependency_rows
                ),
            }
            for product_id in sorted({row["product_id"] for row in dependency_rows})
        },
        "nutrient_source_screens": {
            "rows": len(source_rows),
            "supports_growth": sum(row["supports_growth"] for row in source_rows),
        },
        "experimental_validation": {
            "available": experimental_available,
            "status": "VALIDATED" if experimental_available else "NOT_AVAILABLE",
        },
        "checklist_status_counts": {
            status: sum(row["status"] == status for row in checklist)
            for status in sorted({row["status"] for row in checklist})
        },
    }

    output_dir.mkdir(parents=True, exist_ok=True)
    _write_tsv(output_dir / "annotation_coverage.tsv", annotation_rows,
               ("entity_type", "entity_id", "has_name", "annotation_namespace_count", "annotation_namespaces"))
    _write_tsv(output_dir / "mass_charge_audit.tsv", mass_rows,
               ("reaction_id", "status", "active_bounds", "exclusion_reasons", "missing_formula_metabolites", "missing_charge_metabolites", "imbalance_json"))
    _write_tsv(output_dir / "growth_conditions.tsv", growth_rows,
               ("condition_id", "task_id", "solver_status", "growth_flux", "growth_positive", "interpretation"))
    _write_tsv(output_dir / "robustness.tsv", robustness_rows,
               ("axis_id", "exchange_reaction_id", "uptake_limit", "solver_status", "growth_flux"))
    _write_tsv(output_dir / "nutrient_source_screen.tsv", source_rows,
               ("screen_id", "source_id", "exchange_reaction_id", "uptake_limit", "normalization_basis", "solver_status", "growth_flux", "growth_positive", "source_uptake_flux", "source_used", "supports_growth"))
    _write_tsv(output_dir / "biomass_precursors.tsv", precursor_rows,
               ("metabolite_id", "metabolite_name", "biomass_coefficient", "solver_status", "maximum_demand_flux", "producible"))
    _write_tsv(output_dir / "gene_essentiality.tsv", gene_rows,
               ("condition_id", "gene_ids", "solver_status", "wild_type_growth", "knockout_growth", "growth_ratio", "classification"))
    _write_tsv(output_dir / "reaction_essentiality.tsv", reaction_rows,
               ("condition_id", "reaction_ids", "solver_status", "wild_type_growth", "knockout_growth", "growth_ratio", "classification"))
    _write_tsv(output_dir / "targeted_double_gene_deletion.tsv", synthetic_rows,
               ("condition_id", "gene_a", "gene_b", "single_ratio_a", "single_ratio_b", "double_knockout_growth", "double_growth_ratio", "solver_status", "synthetic_lethal", "screen_scope"))
    _write_tsv(output_dir / "flux_solutions.tsv", flux_rows,
               ("reaction_id", "fba_flux", "pfba_flux", "reduced_cost", "active_fba", "active_pfba"))
    _write_tsv(output_dir / "shadow_prices.tsv", shadow_rows,
               ("metabolite_id", "shadow_price"))
    _write_tsv(output_dir / "flux_variability.tsv", fva_rows,
               ("fraction_of_optimum", "reaction_id", "minimum", "maximum", "span", "can_be_zero"))
    _write_tsv(output_dir / "blocked_reactions.tsv", blocked_rows,
               ("reaction_id", "blocked_in_baseline_condition", "blocked_with_open_exchanges", "zero_bounds"))
    _write_tsv(output_dir / "product_feasibility.tsv", product_rows,
               ("product_id", "target_type", "target_id", "growth_solver_status", "maximum_growth", "product_solver_status", "maximum_product_flux", "theoretical_carbon_yield", "experimentally_calibrated"))
    _write_tsv(output_dir / "production_envelopes.tsv", envelope_rows,
               ("product_id", "growth_fraction", "minimum_growth_flux", "minimum_product_flux", "maximum_product_flux", "minimum_solver_status", "maximum_solver_status"))
    _write_tsv(output_dir / "product_gene_dependencies.tsv", dependency_rows,
               ("product_id", "gene_ids", "solver_status", "wild_type_product_flux", "knockout_product_flux", "product_flux_ratio", "product_essential"))
    _write_tsv(output_dir / "external_evidence.tsv", evidence_rows,
               ("evidence_id", "path", "exists", "artifact_sha256", "expected_artifact_sha256", "artifact_hash_matches", "model_identity_matches", "status_field_present", "reported_status", "status_accepted", "identity_bound", "interpretation"))
    _write_tsv(output_dir / "checklist.tsv", checklist,
               ("check_id", "check", "status", "evidence"))
    _write_json(output_dir / "benchmark_summary.json", summary)
    (output_dir / "README.md").write_text(_render_readme(summary, checklist), encoding="utf-8")
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "model_sha256": model_sha256,
        "config_sha256": _sha256(config_path),
        "artifacts": {
            path.name: _sha256(path)
            for path in sorted(output_dir.iterdir())
            if path.is_file() and path.name != "run_manifest.json"
        },
    }
    _write_json(output_dir / "run_manifest.json", manifest)
    return summary


def comparison_row(summary: Mapping[str, Any]) -> dict[str, Any]:
    inventory = summary["inventory"]
    essentiality = summary["essentiality"]
    products = {row["product_id"]: row for row in summary["products"]}
    return {
        "model_id": summary["model_id"],
        "model_sha256": summary["model_sha256"],
        "run_status": summary["run_status"],
        "reactions": inventory["reactions"],
        "metabolites": inventory["metabolites"],
        "genes": inventory["genes"],
        "internal_gpr_coverage": inventory["internal_gpr_coverage"],
        "metabolite_formula_coverage": inventory["metabolite_formula_coverage"],
        "metabolite_charge_coverage": inventory["metabolite_charge_coverage"],
        "baseline_growth": summary["flux_solution_space"]["fba_objective"],
        "open_exchange_blocked_reactions": summary["flux_solution_space"]["open_exchange_blocked_reactions"],
        "strict_essential_genes": essentiality["strict_essential_gene_count"],
        "strict_essential_reactions": essentiality["strict_essential_reaction_count"],
        "synthetic_lethal_pairs": essentiality["synthetic_lethal_pair_count"],
        "dha_max_flux": products.get("DHA", {}).get("maximum_product_flux"),
        "epa_max_flux": products.get("EPA", {}).get("maximum_product_flux"),
        "tag_max_flux": products.get("TAG", {}).get("maximum_product_flux"),
        "experimental_validation_status": summary["experimental_validation"]["status"],
    }


COMPARISON_FIELDS = (
    "model_id", "model_sha256", "run_status", "reactions", "metabolites", "genes",
    "internal_gpr_coverage", "metabolite_formula_coverage", "metabolite_charge_coverage",
    "baseline_growth", "open_exchange_blocked_reactions", "strict_essential_genes",
    "strict_essential_reactions", "synthetic_lethal_pairs", "dha_max_flux",
    "epa_max_flux", "tag_max_flux", "experimental_validation_status",
)


def write_comparison(summaries: Iterable[Mapping[str, Any]], output_path: Path) -> None:
    rows = sorted(
        (comparison_row(summary) for summary in summaries),
        key=lambda row: (str(row["model_id"]), str(row["model_sha256"])),
    )
    _write_tsv(output_path, rows, COMPARISON_FIELDS)
