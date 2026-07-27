"""Build a conservative sugar-phenotype-gated iHX308 simulation model."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

from cobra.io import read_sbml_model, write_sbml_model
from cobra.util.solver import linear_reaction_coefficients


EXPECTED_INPUT_SHA256 = (
    "e4be198b78533e63557b8ac02711ec7e5c547c7fbf40d66d360f57a17a020210"
)
ALLOWED_ACTIONS = {
    "retain_import",
    "close_import_confirmed_negative",
    "close_import_pending_positive_evidence",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_gate_config(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError("Sugar phenotype gate config is empty")
    required = {
        "sugar_id", "sugar_class", "exchange_reaction_id",
        "external_metabolite_id", "carbon_atoms", "transport_reaction_ids",
        "phenotype_status", "evidence_status", "action",
        "evidence_provenance", "interpretation",
    }
    if not required.issubset(rows[0]):
        raise ValueError(f"Missing gate columns: {sorted(required - set(rows[0]))}")
    if len({row["sugar_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate sugar_id in gate config")
    transport_ids: list[str] = []
    for row in rows:
        if row["action"] not in ALLOWED_ACTIONS:
            raise ValueError(f"Unsupported gate action: {row['action']}")
        if int(row["carbon_atoms"]) not in {5, 6}:
            raise ValueError(f"Unexpected carbon count for {row['sugar_id']}")
        identifiers = [
            item for item in row["transport_reaction_ids"].split(";") if item
        ]
        if not identifiers:
            raise ValueError(f"No transport reactions for {row['sugar_id']}")
        transport_ids.extend(identifiers)
    if len(set(transport_ids)) != len(transport_ids):
        raise ValueError("Transport reaction assigned to more than one sugar")
    return rows


def _reaction_state(
    model: Any,
) -> dict[str, tuple[dict[str, float], float, float, str]]:
    return {
        reaction.id: (
            {
                metabolite.id: float(coefficient)
                for metabolite, coefficient in reaction.metabolites.items()
            },
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            reaction.gene_reaction_rule,
        )
        for reaction in model.reactions
    }


def _objective(model: Any) -> dict[str, float]:
    return {
        reaction.id: float(coefficient)
        for reaction, coefficient in linear_reaction_coefficients(model).items()
    }


def close_import_direction(reaction: Any, external_metabolite_id: str) -> str:
    """Disable only external-to-internal flux and preserve possible export."""
    external = reaction.model.metabolites.get_by_id(external_metabolite_id)
    coefficient = reaction.metabolites.get(external)
    if coefficient is None:
        raise ValueError(
            f"{reaction.id} does not contain external metabolite "
            f"{external_metabolite_id}"
        )
    internal = [
        metabolite
        for metabolite in reaction.metabolites
        if metabolite.id != external_metabolite_id
        and metabolite.compartment != external.compartment
    ]
    if not internal:
        raise ValueError(f"{reaction.id} is not an external/internal transport")
    if coefficient < 0:
        reaction.upper_bound = min(0.0, float(reaction.upper_bound))
        return "positive_flux_import_closed"
    if coefficient > 0:
        reaction.lower_bound = max(0.0, float(reaction.lower_bound))
        return "negative_flux_import_closed"
    raise ValueError(f"{reaction.id} has zero external coefficient")


def transport_candidates(model: Any, external_metabolite_id: str) -> set[str]:
    external = model.metabolites.get_by_id(external_metabolite_id)
    return {
        reaction.id
        for reaction in external.reactions
        if any(
            metabolite.compartment != external.compartment
            for metabolite in reaction.metabolites
        )
    }


def build_phenotype_gated_model(
    input_model_path: Path,
    gate_config_path: Path,
    output_directory: Path,
) -> dict[str, Any]:
    input_model_path = input_model_path.resolve()
    gate_config_path = gate_config_path.resolve()
    output_directory = output_directory.resolve()
    observed_hash = sha256_file(input_model_path)
    if observed_hash != EXPECTED_INPUT_SHA256:
        raise ValueError(
            f"Input model SHA-256 mismatch: {observed_hash} != "
            f"{EXPECTED_INPUT_SHA256}"
        )

    rows = read_gate_config(gate_config_path)
    model = read_sbml_model(str(input_model_path))
    before_state = _reaction_state(model)
    before_objective = _objective(model)
    before_ids = {
        "reactions": {reaction.id for reaction in model.reactions},
        "metabolites": {metabolite.id for metabolite in model.metabolites},
        "genes": {gene.id for gene in model.genes},
    }
    before_flux = float(model.slim_optimize())

    ledger: list[dict[str, str]] = []
    gated_reaction_ids: set[str] = set()
    for row in rows:
        configured_transport_ids = set(row["transport_reaction_ids"].split(";"))
        observed_transport_ids = transport_candidates(
            model, row["external_metabolite_id"]
        )
        if configured_transport_ids != observed_transport_ids:
            raise ValueError(
                f"Incomplete transport gate for {row['sugar_id']}: configured "
                f"{sorted(configured_transport_ids)}, observed "
                f"{sorted(observed_transport_ids)}"
            )
        for reaction_id in row["transport_reaction_ids"].split(";"):
            reaction = model.reactions.get_by_id(reaction_id)
            old_bounds = tuple(float(value) for value in reaction.bounds)
            if row["action"] == "retain_import":
                gate_operation = "retained_by_positive_phenotype"
            else:
                gate_operation = close_import_direction(
                    reaction, row["external_metabolite_id"]
                )
                gated_reaction_ids.add(reaction_id)
            new_bounds = tuple(float(value) for value in reaction.bounds)
            reaction.annotation["hx308.phenotype_gate_sugar"] = row["sugar_id"]
            reaction.annotation["hx308.phenotype_gate_action"] = row["action"]
            reaction.annotation["hx308.phenotype_gate_evidence_status"] = row[
                "evidence_status"
            ]
            reaction.annotation["hx308.phenotype_gate_provenance"] = row[
                "evidence_provenance"
            ]
            ledger.append({
                "sugar_id": row["sugar_id"],
                "phenotype_status": row["phenotype_status"],
                "transport_reaction_id": reaction_id,
                "old_lower_bound": f"{old_bounds[0]:.12g}",
                "old_upper_bound": f"{old_bounds[1]:.12g}",
                "new_lower_bound": f"{new_bounds[0]:.12g}",
                "new_upper_bound": f"{new_bounds[1]:.12g}",
                "gate_operation": gate_operation,
                "action": row["action"],
                "evidence_status": row["evidence_status"],
                "evidence_provenance": row["evidence_provenance"],
                "interpretation": row["interpretation"],
            })

    model.id = "iHX308_GEM_v0_5new_phenotype_gated"
    model.name = "iHX308 GEM v0.5new conservative sugar phenotype gate"
    if _objective(model) != before_objective:
        raise AssertionError("Objective changed during phenotype gating")
    for reaction_id, before in before_state.items():
        reaction = model.reactions.get_by_id(reaction_id)
        after = (
            {
                metabolite.id: float(coefficient)
                for metabolite, coefficient in reaction.metabolites.items()
            },
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            reaction.gene_reaction_rule,
        )
        if reaction_id not in gated_reaction_ids:
            if after != before:
                raise AssertionError(
                    f"Non-gated executable reaction changed: {reaction_id}"
                )
        else:
            if after[0] != before[0] or after[3] != before[3]:
                raise AssertionError(
                    f"Gated reaction chemistry/GPR changed: {reaction_id}"
                )
            if after[1] < before[1] or after[2] > before[2]:
                raise AssertionError(f"Gate widened bounds: {reaction_id}")

    output_directory.mkdir(parents=True, exist_ok=True)
    output_model_path = (
        output_directory / "iHX308-GEM-v0.5new-phenotype-gated.xml"
    )
    write_sbml_model(model, str(output_model_path))
    roundtrip = read_sbml_model(str(output_model_path))
    after_ids = {
        "reactions": {reaction.id for reaction in roundtrip.reactions},
        "metabolites": {metabolite.id for metabolite in roundtrip.metabolites},
        "genes": {gene.id for gene in roundtrip.genes},
    }
    if after_ids != before_ids:
        raise AssertionError("Entity sets changed after phenotype gating")
    if _objective(roundtrip) != before_objective:
        raise AssertionError("Objective changed after SBML round-trip")
    if _reaction_state(roundtrip) != _reaction_state(model):
        raise AssertionError("Reaction executable state changed after round-trip")

    ledger_path = output_directory / "sugar_transport_gate_ledger.tsv"
    with ledger_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(ledger[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(ledger)
    manifest = {
        "status": "BUILT_V05NEW_PHENOTYPE_GATED",
        "version": "v0.5new-phenotype-gated",
        "input_model": {
            "path": input_model_path.as_posix(),
            "sha256": observed_hash,
        },
        "gate_config": {
            "path": gate_config_path.as_posix(),
            "sha256": sha256_file(gate_config_path),
        },
        "output_model": {
            "path": output_model_path.as_posix(),
            "sha256": sha256_file(output_model_path),
            "reactions": len(roundtrip.reactions),
            "metabolites": len(roundtrip.metabolites),
            "genes": len(roundtrip.genes),
            "gpr_reactions": sum(
                bool(reaction.gene_reaction_rule)
                for reaction in roundtrip.reactions
            ),
            "default_objective_flux": float(roundtrip.slim_optimize()),
        },
        "gating": {
            "reviewed_sugars": len(rows),
            "reviewed_transport_reactions": len(ledger),
            "uptake_gated_transport_reactions": len(gated_reaction_ids),
            "retained_positive_transport_reactions": (
                len(ledger) - len(gated_reaction_ids)
            ),
            "gated_reaction_ids": sorted(gated_reaction_ids),
            "reaction_deletions": 0,
            "metabolite_deletions": 0,
            "gene_deletions": 0,
            "gpr_changes": 0,
            "stoichiometry_changes": 0,
            "swap_constraints_added": False,
            "export_direction_preserved_when_originally_reversible": True,
        },
        "invariants": {
            "entity_sets_identical": True,
            "objective_identical": True,
            "non_gated_executable_state_identical": True,
            "default_objective_flux_before": before_flux,
            "default_objective_flux_after": float(roundtrip.slim_optimize()),
        },
    }
    (output_directory / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return manifest
