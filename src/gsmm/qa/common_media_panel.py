"""Auditable cross-microbe culture-media growth screening for a COBRA model.

The panel deliberately separates named laboratory recipes from model uptake
bounds.  Bounds are finite screening assumptions, not concentration-to-flux
conversions and therefore do not turn biomass objective values into measured
specific growth rates.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import platform
from collections import Counter
from pathlib import Path
from typing import Any, Mapping, Sequence

from gsmm.qa.tasks import close_all_uptake


SCHEMA_VERSION = "1.0.0"
REPORT_DECIMAL_PLACES = 7
VARIANTS = ("aerobic", "anoxic", "carbon_free", "nitrogen_free")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _canonical_float(value: float) -> float:
    rounded = round(float(value), REPORT_DECIMAL_PLACES)
    return 0.0 if rounded == 0.0 else rounded


def _format(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if value is None:
        return ""
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return str(_canonical_float(value))
    return str(value)


def _write_tsv(
    path: Path, rows: Sequence[Mapping[str, Any]], fields: Sequence[str],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(fields), delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: _format(row.get(field)) for field in fields})


def _write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def load_config(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    required = {
        "schema_version", "model_id", "model_path", "expected_model_sha256",
        "biomass_reaction_id", "reference_medium_id", "growth_threshold",
        "component_sets", "media", "rescue_components", "experimental_panel",
        "source_registry_path", "expected_source_registry_sha256",
    }
    missing = required - set(payload)
    if missing:
        raise ValueError(f"Common-media config missing fields: {sorted(missing)}")
    if payload["schema_version"] != SCHEMA_VERSION:
        raise ValueError(f"Unsupported common-media schema: {payload['schema_version']}")
    expected_hash = str(payload["expected_model_sha256"]).lower()
    if len(expected_hash) != 64 or any(c not in "0123456789abcdef" for c in expected_hash):
        raise ValueError("expected_model_sha256 must be a 64-character SHA-256")
    expected_source_hash = str(payload["expected_source_registry_sha256"]).lower()
    if len(expected_source_hash) != 64 or any(
        c not in "0123456789abcdef" for c in expected_source_hash
    ):
        raise ValueError(
            "expected_source_registry_sha256 must be a 64-character SHA-256"
        )
    threshold = float(payload["growth_threshold"])
    if not math.isfinite(threshold) or threshold <= 0:
        raise ValueError("growth_threshold must be finite and positive")

    set_names = set(payload["component_sets"])
    medium_ids: list[str] = []
    for medium in payload["media"]:
        medium_id = str(medium.get("medium_id", ""))
        if not medium_id:
            raise ValueError("Every medium requires medium_id")
        medium_ids.append(medium_id)
        unknown = set(medium.get("component_sets", [])) - set_names
        if unknown:
            raise ValueError(f"{medium_id} has unknown component sets: {sorted(unknown)}")
        if not medium.get("source_ids"):
            raise ValueError(f"{medium_id} requires at least one source_id")
    if len(medium_ids) != len(set(medium_ids)):
        raise ValueError("Duplicate medium_id in common-media config")
    if payload["reference_medium_id"] not in set(medium_ids):
        raise ValueError("reference_medium_id is not present in media")
    return payload


def _resolve(root: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root / path


def _merge_component(
    merged: dict[str, dict[str, Any]], exchange_id: str, component: Mapping[str, Any],
) -> None:
    lower = float(component["lower_bound"])
    upper = float(component.get("upper_bound", 1000.0))
    if not all(math.isfinite(value) for value in (lower, upper)) or lower > upper:
        raise ValueError(f"Invalid bounds for {exchange_id}: {lower}, {upper}")
    entry = merged.get(exchange_id)
    if entry is None:
        merged[exchange_id] = {
            "exchange_id": exchange_id,
            "lower_bound": lower,
            "upper_bound": upper,
            "component_classes": {str(component["component_class"])},
            "notes": {str(component.get("note", ""))},
        }
        return
    entry["lower_bound"] = min(float(entry["lower_bound"]), lower)
    entry["upper_bound"] = max(float(entry["upper_bound"]), upper)
    entry["component_classes"].add(str(component["component_class"]))
    entry["notes"].add(str(component.get("note", "")))


def expand_medium(config: Mapping[str, Any], medium: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    """Expand reusable component sets and explicit overrides into reaction bounds."""
    merged: dict[str, dict[str, Any]] = {}
    for set_name in medium.get("component_sets", []):
        for exchange_id, component in config["component_sets"][set_name].items():
            _merge_component(merged, exchange_id, component)
    for exchange_id, component in medium.get("bounds", {}).items():
        _merge_component(merged, exchange_id, component)
    return merged


def _exchange_metabolite(model: Any, exchange_id: str) -> Any:
    if exchange_id not in model.reactions:
        raise ValueError(f"Mapped exchange is absent from model: {exchange_id}")
    reaction = model.reactions.get_by_id(exchange_id)
    if reaction not in model.exchanges:
        raise ValueError(f"Mapped reaction is not an exchange: {exchange_id}")
    metabolites = list(reaction.metabolites)
    if len(metabolites) != 1 or list(reaction.metabolites.values())[0] >= 0:
        raise ValueError(f"Unsupported exchange convention: {exchange_id}")
    return metabolites[0]


def validate_mappings(model: Any, expanded: Mapping[str, Mapping[str, Any]]) -> None:
    for exchange_id in expanded:
        _exchange_metabolite(model, exchange_id)


def _variant_bounds(
    model: Any, expanded: Mapping[str, Mapping[str, Any]], variant: str,
) -> tuple[dict[str, tuple[float, float]], list[str]]:
    if variant not in VARIANTS:
        raise ValueError(f"Unknown medium variant: {variant}")
    bounds = {
        exchange_id: (float(item["lower_bound"]), float(item["upper_bound"]))
        for exchange_id, item in expanded.items()
    }
    removed: list[str] = []
    if variant == "anoxic" and "EX_o2_e" in bounds:
        lower, upper = bounds["EX_o2_e"]
        bounds["EX_o2_e"] = (max(0.0, lower), upper)
        removed.append("EX_o2_e")
    element = "C" if variant == "carbon_free" else "N" if variant == "nitrogen_free" else ""
    if element:
        for exchange_id, (lower, upper) in list(bounds.items()):
            if lower >= 0:
                continue
            metabolite = _exchange_metabolite(model, exchange_id)
            try:
                element_count = float((metabolite.elements or {}).get(element, 0))
            except (TypeError, ValueError):
                element_count = 0.0
            if element_count > 0:
                bounds[exchange_id] = (0.0, upper)
                removed.append(exchange_id)
    return bounds, sorted(removed)


def _configure(model: Any, bounds: Mapping[str, tuple[float, float]], biomass_id: str) -> None:
    close_all_uptake(model)
    # Exchange collections can omit sink/demand-style boundaries.  Close every
    # boundary uptake direction so a medium cannot inherit an unlisted source.
    for reaction in model.boundary:
        coefficients = list(reaction.metabolites.values())
        if len(coefficients) != 1:
            reaction.bounds = (0.0, 0.0)
        elif coefficients[0] < 0 and reaction.lower_bound < 0:
            reaction.lower_bound = 0.0
        elif coefficients[0] > 0 and reaction.upper_bound > 0:
            reaction.upper_bound = 0.0
    for exchange_id, reaction_bounds in bounds.items():
        model.reactions.get_by_id(exchange_id).bounds = reaction_bounds
    model.objective = model.reactions.get_by_id(biomass_id)


def _optimize(model: Any) -> tuple[float, str, Any]:
    solution = model.optimize()
    if solution.status != "optimal" or solution.objective_value is None:
        return 0.0, str(solution.status), solution
    value = float(solution.objective_value)
    if not math.isfinite(value):
        return 0.0, "non_finite_objective", solution
    return max(0.0, value), str(solution.status), solution


def _scope_status(medium: Mapping[str, Any], variant: str) -> str:
    light = str(medium.get("light_requirement", "none"))
    if light == "required":
        return "LIGHT_INPUT_UNMAPPED"
    if light == "optional" and variant in {"aerobic", "anoxic"}:
        return "HETEROTROPHIC_COMPONENT_ONLY"
    return "WITHIN_HETEROTROPHIC_MODEL_SCOPE"


def run_panel(config_path: Path, output: Path, root: Path) -> dict[str, Any]:
    """Run all media variants, controls, omission checks and rescue probes."""
    import cobra

    config = load_config(config_path)
    model_path = _resolve(root, str(config["model_path"])).resolve()
    observed_hash = sha256_file(model_path)
    if observed_hash != str(config["expected_model_sha256"]).lower():
        raise ValueError(
            f"Model SHA-256 mismatch: expected {config['expected_model_sha256']}, "
            f"observed {observed_hash}"
        )
    model = cobra.io.read_sbml_model(str(model_path))
    biomass_id = str(config["biomass_reaction_id"])
    if biomass_id not in model.reactions:
        raise ValueError(f"Biomass reaction is absent: {biomass_id}")
    threshold = float(config["growth_threshold"])

    source_registry_path = _resolve(root, str(config["source_registry_path"]))
    observed_source_hash = sha256_file(source_registry_path)
    if observed_source_hash != str(config["expected_source_registry_sha256"]).lower():
        raise ValueError(
            "Source registry SHA-256 mismatch: expected "
            f"{config['expected_source_registry_sha256']}, observed {observed_source_hash}"
        )
    with source_registry_path.open(encoding="utf-8", newline="") as handle:
        source_rows = list(csv.DictReader(handle, delimiter="\t"))
    registered_source_ids = {str(row.get("source_id", "")) for row in source_rows}
    if "" in registered_source_ids or len(registered_source_ids) != len(source_rows):
        raise ValueError("Source registry contains blank or duplicate source_id values")
    used_source_ids = {
        str(source_id)
        for medium in config["media"]
        for source_id in medium["source_ids"]
    }
    unregistered = used_source_ids - registered_source_ids
    if unregistered:
        raise ValueError(f"Unregistered common-media source IDs: {sorted(unregistered)}")

    expanded_by_medium: dict[str, dict[str, dict[str, Any]]] = {}
    medium_by_id = {str(item["medium_id"]): item for item in config["media"]}
    expanded_rows: list[dict[str, Any]] = []
    for medium_id, medium in medium_by_id.items():
        expanded = expand_medium(config, medium)
        validate_mappings(model, expanded)
        expanded_by_medium[medium_id] = expanded
        for exchange_id, item in sorted(expanded.items()):
            metabolite = _exchange_metabolite(model, exchange_id)
            expanded_rows.append({
                "medium_id": medium_id,
                "exchange_id": exchange_id,
                "boundary_metabolite_id": metabolite.id,
                "boundary_formula": metabolite.formula or "",
                "lower_bound": item["lower_bound"],
                "upper_bound": item["upper_bound"],
                "component_classes": ";".join(sorted(item["component_classes"])),
                "notes": "; ".join(sorted(note for note in item["notes"] if note)),
            })

    predictions: list[dict[str, Any]] = []
    uptake_rows: list[dict[str, Any]] = []
    raw_results: dict[tuple[str, str], float] = {}
    for medium_id, medium in medium_by_id.items():
        expanded = expanded_by_medium[medium_id]
        for variant in VARIANTS:
            bounds, removed = _variant_bounds(model, expanded, variant)
            with model:
                _configure(model, bounds, biomass_id)
                growth, solver_status, solution = _optimize(model)
                if solver_status == "optimal":
                    for exchange_id in sorted(bounds):
                        flux = float(solution.fluxes.get(exchange_id, 0.0))
                        if flux < -threshold:
                            uptake_rows.append({
                                "medium_id": medium_id,
                                "variant": variant,
                                "exchange_id": exchange_id,
                                "uptake_flux": -flux,
                            })
            raw_results[(medium_id, variant)] = growth
            predictions.append({
                "medium_id": medium_id,
                "medium_name": medium["medium_name"],
                "group": medium["group"],
                "organism_scope": medium["organism_scope"],
                "medium_type": medium["medium_type"],
                "mapping_precision": medium["mapping_precision"],
                "variant": variant,
                "solver_status": solver_status,
                "biomass_flux_model_units": growth,
                "predicted_growth": growth > threshold,
                "scope_status": _scope_status(medium, variant),
                "removed_uptakes": ";".join(removed),
                "source_ids": ";".join(medium["source_ids"]),
                "recipe_summary": medium["recipe_summary"],
                "interpretation": medium.get("interpretation", "screening_only"),
            })

    reference_id = str(config["reference_medium_id"])
    reference_growth = raw_results[(reference_id, "aerobic")]
    if reference_growth <= threshold:
        raise ValueError("Reference medium does not support simulated growth")
    for row in predictions:
        row["relative_to_reference"] = (
            float(row["biomass_flux_model_units"]) / reference_growth
        )

    omission_rows: list[dict[str, Any]] = []
    for medium_id, medium in medium_by_id.items():
        baseline = raw_results[(medium_id, "aerobic")]
        if baseline <= threshold:
            continue
        expanded = expanded_by_medium[medium_id]
        base_bounds, _ = _variant_bounds(model, expanded, "aerobic")
        for exchange_id, item in sorted(expanded.items()):
            classes = set(item["component_classes"])
            if "physical_support" in classes or base_bounds[exchange_id][0] >= 0:
                continue
            omission_bounds = dict(base_bounds)
            omission_bounds[exchange_id] = (0.0, omission_bounds[exchange_id][1])
            with model:
                _configure(model, omission_bounds, biomass_id)
                growth, status, _ = _optimize(model)
            ratio = growth / baseline if baseline > threshold else 0.0
            omission_rows.append({
                "medium_id": medium_id,
                "exchange_id": exchange_id,
                "component_classes": ";".join(sorted(classes)),
                "baseline_biomass_flux": baseline,
                "omission_biomass_flux": growth,
                "fraction_of_baseline": ratio,
                "in_silico_effect": (
                    "essential" if growth <= threshold else
                    "strong" if ratio < 0.5 else
                    "moderate" if ratio < 0.9 else "no_material_effect"
                ),
                "solver_status": status,
            })

    rescue_rows: list[dict[str, Any]] = []
    for medium_id, medium in medium_by_id.items():
        baseline = raw_results[(medium_id, "aerobic")]
        if baseline > threshold:
            continue
        expanded = expanded_by_medium[medium_id]
        base_bounds, _ = _variant_bounds(model, expanded, "aerobic")
        for rescue in config["rescue_components"]:
            exchange_id = str(rescue["exchange_id"])
            _exchange_metabolite(model, exchange_id)
            rescue_bounds = dict(base_bounds)
            old_lower, old_upper = rescue_bounds.get(exchange_id, (0.0, 1000.0))
            rescue_bounds[exchange_id] = (
                min(old_lower, float(rescue["lower_bound"])), old_upper,
            )
            with model:
                _configure(model, rescue_bounds, biomass_id)
                growth, status, _ = _optimize(model)
            rescue_rows.append({
                "medium_id": medium_id,
                "rescue_id": rescue["rescue_id"],
                "exchange_id": exchange_id,
                "baseline_biomass_flux": baseline,
                "rescued_biomass_flux": growth,
                "rescued_growth": growth > threshold,
                "solver_status": status,
            })

    experimental_rows = []
    for item in config["experimental_panel"]:
        medium_id = str(item["medium_id"])
        if medium_id not in medium_by_id:
            raise ValueError(f"Experimental panel has unknown medium: {medium_id}")
        variant = str(item.get("variant", "aerobic"))
        if variant not in VARIANTS:
            raise ValueError(f"Experimental panel has unknown variant: {variant}")
        experimental_rows.append({
            "priority": item["priority"],
            "medium_id": medium_id,
            "medium_name": medium_by_id[medium_id]["medium_name"],
            "variant": variant,
            "role": item["role"],
            "predicted_growth": raw_results[(medium_id, variant)] > threshold,
            "predicted_relative_growth": raw_results[(medium_id, variant)] / reference_growth,
            "suggested_biological_replicates": item.get("suggested_biological_replicates", 3),
            "minimal_timepoints_h": item.get("minimal_timepoints_h", "0;24;48;72"),
            "required_measurements": item.get("required_measurements", "OD_or_absorbance;qualitative_growth"),
            "optional_measurements": item.get("optional_measurements", "final_dry_weight;final_glucose"),
            "selection_reason": item["selection_reason"],
        })

    validation_template = []
    for row in experimental_rows:
        validation_template.append({
            "medium_id": row["medium_id"],
            "variant": row["variant"],
            "biological_replicate": "1-3",
            "inoculum_batch": "",
            "temperature_c": "",
            "shaking_rpm": "",
            "working_volume_ml": "",
            "od_0h": "",
            "od_24h": "",
            "od_48h": "",
            "od_72h": "",
            "qualitative_growth_72h": "",
            "final_dry_weight_g_l_optional": "",
            "final_glucose_g_l_optional": "",
            "notes": "",
        })

    output.mkdir(parents=True, exist_ok=True)
    prediction_fields = (
        "medium_id", "medium_name", "group", "organism_scope", "medium_type",
        "mapping_precision", "variant", "solver_status", "biomass_flux_model_units",
        "relative_to_reference", "predicted_growth", "scope_status", "removed_uptakes",
        "source_ids", "recipe_summary", "interpretation",
    )
    _write_tsv(output / "media_predictions.tsv", predictions, prediction_fields)
    _write_tsv(output / "expanded_media_bounds.tsv", expanded_rows, (
        "medium_id", "exchange_id", "boundary_metabolite_id", "boundary_formula",
        "lower_bound", "upper_bound", "component_classes", "notes",
    ))
    _write_tsv(output / "media_uptake_fluxes.tsv", uptake_rows, (
        "medium_id", "variant", "exchange_id", "uptake_flux",
    ))
    _write_tsv(output / "media_single_omission.tsv", omission_rows, (
        "medium_id", "exchange_id", "component_classes", "baseline_biomass_flux",
        "omission_biomass_flux", "fraction_of_baseline", "in_silico_effect", "solver_status",
    ))
    _write_tsv(output / "media_rescue.tsv", rescue_rows, (
        "medium_id", "rescue_id", "exchange_id", "baseline_biomass_flux",
        "rescued_biomass_flux", "rescued_growth", "solver_status",
    ))
    _write_tsv(output / "minimal_experimental_panel.tsv", experimental_rows, (
        "priority", "medium_id", "medium_name", "variant", "role", "predicted_growth",
        "predicted_relative_growth", "suggested_biological_replicates", "minimal_timepoints_h",
        "required_measurements", "optional_measurements", "selection_reason",
    ))
    _write_tsv(output / "experimental_validation_template.tsv", validation_template, (
        "medium_id", "variant", "biological_replicate", "inoculum_batch", "temperature_c",
        "shaking_rpm", "working_volume_ml", "od_0h", "od_24h", "od_48h", "od_72h",
        "qualitative_growth_72h", "final_dry_weight_g_l_optional",
        "final_glucose_g_l_optional", "notes",
    ))

    status_counts = Counter(
        f"{row['variant']}:{'growth' if row['predicted_growth'] else 'no_growth'}"
        for row in predictions
    )
    summary = {
        "schema_version": SCHEMA_VERSION,
        "run_status": "COMPLETED_WITH_DECLARED_LIMITATIONS",
        "model_id": config["model_id"],
        "model_path": str(config["model_path"]),
        "model_sha256": observed_hash,
        "config_sha256": sha256_file(config_path),
        "source_registry_path": str(config["source_registry_path"]),
        "source_registry_sha256": observed_source_hash,
        "biomass_reaction_id": biomass_id,
        "growth_threshold": threshold,
        "medium_count": len(medium_by_id),
        "variant_count": len(VARIANTS),
        "prediction_count": len(predictions),
        "reference_medium_id": reference_id,
        "reference_biomass_flux_model_units": _canonical_float(reference_growth),
        "status_counts": dict(sorted(status_counts.items())),
        "light_input_exchange_present": any(
            token in reaction.id.lower()
            for reaction in model.reactions
            for token in ("photon", "light")
        ),
        "interpretation": (
            "Biomass fluxes are unit-consistent model screening values under finite assumed "
            "uptake caps. They are not measured specific growth rates (h^-1), yields or titers."
        ),
        "complex_medium_policy": (
            "Undefined digests/extracts/infusions are bounded amino-acid, vitamin and ion "
            "proxies; predictions are lower-confidence than exact chemically defined mappings."
        ),
        "negative_control_policy": (
            "Carbon-free and nitrogen-free controls close every enabled uptake whose boundary "
            "formula contains C or N, respectively."
        ),
        "software": {
            "python": platform.python_version(),
            "cobra": cobra.__version__,
            "solver": str(model.solver.interface.__name__),
        },
    }
    _write_json(output / "panel_summary.json", summary)
    readme = f"""# HX308 common-media growth panel

This report screens **{len(medium_by_id)} named media** across aerobic, anoxic,
strict carbon-free and strict nitrogen-free variants ({len(predictions)} solves).
The exact model is `{config['model_path']}` with SHA-256 `{observed_hash}`.

`biomass_flux_model_units` is a model objective under finite assumed uptake caps.
It is **not** a calibrated measured growth rate in h^-1.  Compare media using
`relative_to_reference` only within this panel.  Complex recipes use explicitly
bounded ingredient proxies.  BG-11 and f/2 require light, but this heterotrophic
HX308 model has no photon exchange; their rows are marked `LIGHT_INPUT_UNMAPPED`.
TAP can only test its acetate-supported heterotrophic component.

Use `minimal_experimental_panel.tsv` for a low-burden eight-condition first validation and fill
`experimental_validation_template.tsv` without uploading sequences or restricted
software/data.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    artifacts = {}
    for path in sorted(output.iterdir()):
        if path.is_file() and path.name != "run_manifest.json":
            artifacts[path.name] = sha256_file(path)
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "model_sha256": observed_hash,
        "config_sha256": sha256_file(config_path),
        "source_registry_sha256": observed_source_hash,
        "artifacts": artifacts,
    }
    _write_json(output / "run_manifest.json", manifest)
    return summary
