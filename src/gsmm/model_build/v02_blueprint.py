"""Build the iHX308 v0.2 lipid/terpenoid blueprint and chemical crosswalk.

The bundle is deliberately conservative: an identifier match can establish a
chemical candidate, but direction, compartment and boundary semantics remain
separate decisions.  Reference entities excluded by the frozen applicability
policy never enter the crosswalk.
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import importlib.metadata
import io
import json
import platform
import warnings
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from cobra.io import load_json_model, read_sbml_model

from .v02_baseline import classify_balance


FREEZE_DATE = "2026-07-17"

IDENTIFIER_PRIORITY = (
    ("inchikey", "structure_inchikey", "high"),
    ("chebi", "chebi", "high"),
    ("metanetx.chemical", "metanetx", "medium_high"),
    ("rhea.compound", "rhea_compound", "medium_high"),
    ("kegg.compound", "kegg", "medium"),
    ("bigg.metabolite", "bigg", "medium"),
)

METABOLITE_FIELDS = (
    "reference_id", "reference_metabolite_id", "reference_name",
    "reference_compartment", "reference_formula", "reference_charge",
    "hx308_metabolite_id", "hx308_name", "hx308_compartment",
    "mapping_method", "mapping_confidence", "mapping_status",
    "matched_identifier", "identity_conflict", "compartment_status",
    "lipid_class", "carbon_count", "double_bond_count",
    "double_bond_positions", "configuration", "carrier_form", "sn_definition",
    "reviewer", "review_date", "rationale",
)

REACTION_FIELDS = (
    "reference_id", "reference_reaction_id", "reference_name",
    "hx308_reaction_id", "hx308_name", "mapping_method",
    "mapping_confidence", "mapping_status", "identity_conflict",
    "participant_mapping_status", "stoichiometry_status", "proton_water_status",
    "cofactor_carrier_status", "direction_status", "compartment_status",
    "boundary_status", "reference_bounds", "hx308_bounds", "target_modules",
    "reviewer", "review_date", "rationale",
)

UNMAPPED_FIELDS = (
    "reference_id", "entity_type", "entity_id", "entity_name", "entity_status",
    "reason_code", "details", "review_date",
)

CONFLICT_FIELDS = (
    "conflict_id", "reference_id", "entity_type", "entity_id", "conflict_type",
    "candidate_hx308_ids", "evidence_basis", "resolution_status",
    "simulation_gate", "reviewer", "review_date", "rationale",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(
    path: Path,
    fieldnames: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _values(value: object) -> set[str]:
    if value is None:
        return set()
    if isinstance(value, (list, tuple, set)):
        values = value
    else:
        values = str(value).split(";")
    return {str(item).strip().upper() for item in values if str(item).strip()}


def _normalize_compartment(identifier: str, name: str = "") -> str:
    text = f"{identifier} {name}".lower()
    rules = (
        ("c", ("cytosol", "cytoplasm", "_c", "[c]")),
        ("m", ("mitochond", "_m", "[m]")),
        ("x", ("peroxis", "_x", "[x]", "_p", "[p]")),
        ("r", ("endoplasmic", "reticulum", "_r", "[r]")),
        ("e", ("extracellular", "external", "_e", "[e]")),
        ("n", ("nucleus", "nuclear", "_n", "[n]")),
    )
    for canonical, tokens in rules:
        if identifier.lower() == canonical or any(token in text for token in tokens):
            return canonical
    return identifier.lower()


def _model_format(path: Path) -> str:
    if path.suffix.lower() == ".json":
        return "json"
    if path.suffix.lower() in {".xml", ".sbml"}:
        return "sbml"
    raise ValueError(f"Unsupported model format: {path}")


def _load_model(path: Path) -> Any:
    # All artifacts have already passed the frozen reference QA.  Legacy SBML
    # notes can emit tens of thousands of non-fatal compatibility diagnostics,
    # so keep this derived build quiet while preserving raised parse errors.
    with warnings.catch_warnings(), contextlib.redirect_stderr(io.StringIO()):
        warnings.simplefilter("ignore")
        return load_json_model(path) if _model_format(path) == "json" else read_sbml_model(str(path))


def validate_species_scope(rows: Sequence[Mapping[str, str]]) -> None:
    ids = [row["species_id"] for row in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("lipid species IDs are not unique")
    measured = [row for row in rows if "measured" in row["evidence_resolution"].lower()]
    if measured:
        raise ValueError("scope claims measured HX308 lipids without a frozen lipidomics input")
    explicit = [row for row in rows if row["identity_status"] != "generic_pool"]
    for row in explicit:
        required = (
            "carbon_count", "double_bond_count", "double_bond_positions",
            "configuration", "formula", "charge", "composition_definition",
        )
        missing = [field for field in required if not row[field].strip()]
        if missing:
            raise ValueError(f"explicit species {row['species_id']} lacks {missing}")
    dpa = {row["species_id"]: row for row in rows if "DPA" in row["common_name"]}
    if set(dpa) != {"fa_22_5_n3_c", "fa_22_5_n6_c"}:
        raise ValueError("n-3 and n-6 DPA must be separate canonical scope entries")
    if dpa["fa_22_5_n3_c"]["double_bond_positions"] == dpa["fa_22_5_n6_c"]["double_bond_positions"]:
        raise ValueError("DPA isomers are not structurally distinguished")
    required_dpa = [
        row for row in dpa.values() if row["required_for_v02_task"] == "true"
    ]
    if len(required_dpa) != 1 or required_dpa[0]["species_id"] != "fa_22_5_n6_c":
        raise ValueError("legacy DPA task must bind only the structure-resolved n-6 isomer")
    if required_dpa[0]["v01_candidate_id"] != "c225(6)[c]":
        raise ValueError("n-6 DPA must retain the audited v0.1 identity link")
    tag = next(row for row in rows if row["species_id"].startswith("tag_18_1"))
    if tag["evidence_resolution"] != "reference_defined_task_species":
        raise ValueError("TAG task representative must remain reference-defined")
    if next(row for row in rows if row["species_id"] == "generic_tag_c")["required_for_v02_task"] != "false":
        raise ValueError("generic TAG pool cannot satisfy the v0.2 TAG task")


def validate_blueprint(rows: Sequence[Mapping[str, str]]) -> None:
    ids = [row["blueprint_id"] for row in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("blueprint IDs are not unique")
    required_modules = {
        "acetyl_coa_supply", "malonyl_coa_supply", "redox_supply", "fas",
        "pufa_pks", "elongation_desaturation", "pufa", "kennedy_pathway",
        "phospholipid", "lands_cycle", "lipid_droplet", "beta_oxidation",
        "fatty_acid_transport", "coa_supply", "atp_supply",
        "resource_competition", "mva", "prenyl", "squalene", "sterol",
        "carotenoid",
    }
    observed = {row["module"] for row in rows}
    if missing := sorted(required_modules - observed):
        raise ValueError(f"blueprint omits required modules: {missing}")
    for row in rows:
        if not row["identity_gate"] or not row["direction_gate"] or not row["gpr_gate"]:
            raise ValueError(f"blueprint gate missing for {row['blueprint_id']}")


def _scope_document(rows: Sequence[Mapping[str, str]]) -> dict[str, object]:
    return {
        "schema_version": "1.0.0",
        "freeze_date": FREEZE_DATE,
        "scope_policy": {
            "strategy": "generic_backbone_plus_explicit_target_chain_lengths",
            "measured_hx308_lipidomics_available": False,
            "generic_explicit_conversion_policy": "no_cost_free_conversion",
            "task_species_policy": "reference_defined_not_measured",
            "dpa_policy": "n3_and_n6_are_distinct",
        },
        "species": [dict(row) for row in rows],
    }


def _reaction_text(reaction: Any) -> str:
    return " ".join((reaction.id, reaction.name or "", reaction.subsystem or "")).lower()


def _resolve_blueprint_bindings(
    root: Path,
    blueprint_rows: Sequence[Mapping[str, str]],
    full: Any,
) -> dict[str, dict[str, object]]:
    binding_rows = read_tsv(root / "config/hx308_v02_blueprint_reaction_bindings.tsv")
    expected = {row["blueprint_id"] for row in blueprint_rows}
    observed = {row["blueprint_id"] for row in binding_rows}
    if expected != observed or len(observed) != len(binding_rows):
        raise ValueError(
            "blueprint reaction bindings must contain exactly one row per blueprint ID"
        )
    override_rows = read_tsv(root / "config/hx308_stage1_lipid_overrides.tsv")
    full_ids = {reaction.id for reaction in full.reactions}
    resolved: dict[str, dict[str, object]] = {}
    for row in binding_rows:
        selector = row["selector_kind"]
        if selector == "explicit_reaction_ids":
            ids = [item for item in row["selector_value"].split(";") if item]
        elif selector == "lipid_override_type":
            ids = sorted({
                item["reaction_id"] for item in override_rows
                if item["override_type"] == row["selector_value"]
                and item["acceptance_state"] == "accepted"
            })
            if not ids:
                raise ValueError(
                    f"blueprint selector {row['blueprint_id']} resolved no reactions"
                )
        elif selector == "documented_gap":
            ids = []
            if row["binding_status"] != "network_gap":
                raise ValueError(
                    f"documented gap {row['blueprint_id']} lacks network_gap status"
                )
        else:
            raise ValueError(f"unknown blueprint selector kind: {selector}")
        missing = sorted(set(ids) - full_ids)
        if missing:
            raise ValueError(
                f"blueprint {row['blueprint_id']} binds missing reactions: {missing}"
            )
        resolved[row["blueprint_id"]] = {"row": row, "reaction_ids": ids}
    return resolved


def build_pathway_blueprints(
    root: Path,
    rows: Sequence[Mapping[str, str]],
    full: Any,
    simulation: Any,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    sim_ids = {reaction.id for reaction in simulation.reactions}
    bindings = _resolve_blueprint_bindings(root, rows, full)
    output: list[dict[str, str]] = []
    matrix: list[dict[str, str]] = []
    for row in rows:
        binding = bindings[row["blueprint_id"]]
        binding_row = binding["row"]
        candidates = [full.reactions.get_by_id(identifier) for identifier in binding["reaction_ids"]]
        allowed_compartments = {
            "r" if item == "er" else item
            for item in row["required_compartments"].split(";") if item
        }
        wrong_compartment = [
            reaction.id for reaction in candidates
            if reaction.compartments and not reaction.compartments.intersection(allowed_compartments)
        ]
        if wrong_compartment:
            raise ValueError(
                f"blueprint {row['blueprint_id']} has compartment-incompatible bindings: "
                f"{wrong_compartment}"
            )
        active = [reaction for reaction in candidates if reaction.id in sim_ids and reaction.bounds != (0, 0)]
        balanced = [
            reaction for reaction in active
            if classify_balance(reaction) == ("balanced", "balanced")
        ]
        if not candidates:
            status = "network_gap"
        elif balanced:
            status = "represented_active_balanced_candidate"
        elif active:
            status = "represented_active_gate_incomplete"
        else:
            status = "represented_inactive_or_full_only"
        result = dict(row)
        result.update({
            "binding_selector_kind": str(binding_row["selector_kind"]),
            "binding_selector_value": str(binding_row["selector_value"]),
            "binding_selection_basis": str(binding_row["selection_basis"]),
            "binding_status": str(binding_row["binding_status"]),
            "candidate_reaction_count": str(len(candidates)),
            "active_candidate_count": str(len(active)),
            "active_balanced_count": str(len(balanced)),
            "candidate_reaction_ids": ";".join(sorted(reaction.id for reaction in candidates)),
            "completion_status": status,
            "review_status": "candidate_set_frozen_requires_v02_hard_gate_adjudication",
        })
        output.append(result)
        matrix.append({
            "blueprint_id": row["blueprint_id"],
            "domain": row["domain"],
            "module": row["module"],
            "required_for_v02": row["required_for_v02"],
            "candidate_reaction_count": str(len(candidates)),
            "active_candidate_count": str(len(active)),
            "active_balanced_count": str(len(balanced)),
            "completion_status": status,
            "remaining_gate": (
                "reaction_identity_direction_gpr_compartment_transport_network_safety"
                if candidates else "network_completion_and_all_hard_gates"
            ),
        })
    fields = tuple(rows[0]) + (
        "binding_selector_kind", "binding_selector_value",
        "binding_selection_basis", "binding_status",
        "candidate_reaction_count", "active_candidate_count", "active_balanced_count",
        "candidate_reaction_ids", "completion_status", "review_status",
    )
    lipid = [row for row in output if row["domain"] == "lipid"]
    terpenoid = [row for row in output if row["domain"] == "terpenoid"]
    return lipid, terpenoid, matrix


def _canonical_rank(
    metabolite: Any, simulation_metabolite_ids: set[str]
) -> tuple[int, int, int, str]:
    identifier = metabolite.id
    imported_prefix = identifier.startswith(("ics_", "icy_", "ms_", "MNXM"))
    return (
        0 if identifier in simulation_metabolite_ids else 1,
        1 if imported_prefix else 0,
        len(identifier),
        identifier,
    )


def _identifier_index(model: Any) -> dict[str, dict[str, set[Any]]]:
    index: dict[str, dict[str, set[Any]]] = {
        namespace: defaultdict(set) for namespace, _, _ in IDENTIFIER_PRIORITY
    }
    for metabolite in model.metabolites:
        for namespace, _, _ in IDENTIFIER_PRIORITY:
            for value in _values((metabolite.annotation or {}).get(namespace)):
                index[namespace][value].add(metabolite)
    return index


def _match_metabolite(
    metabolite: Any,
    target_index: Mapping[str, Mapping[str, set[Any]]],
    simulation_metabolite_ids: set[str],
    compartment_names: Mapping[str, str],
) -> tuple[str, list[Any], str, str, str]:
    ref_compartment = _normalize_compartment(
        metabolite.compartment or "", compartment_names.get(metabolite.compartment or "", "")
    )
    for namespace, method, confidence in IDENTIFIER_PRIORITY:
        ref_values = _values((metabolite.annotation or {}).get(namespace))
        candidates = {
            candidate
            for value in ref_values
            for candidate in target_index[namespace].get(value, set())
        }
        if not candidates:
            continue
        same_compartment = {
            candidate for candidate in candidates
            if _normalize_compartment(candidate.compartment or "") == ref_compartment
        }
        candidates = same_compartment or candidates
        ordered = sorted(candidates, key=lambda item: _canonical_rank(item, simulation_metabolite_ids))
        best_rank = _canonical_rank(ordered[0], simulation_metabolite_ids)[:2]
        best = [item for item in ordered if _canonical_rank(item, simulation_metabolite_ids)[:2] == best_rank]
        matched = ";".join(sorted(ref_values & {
            value
            for item in candidates
            for value in _values((item.annotation or {}).get(namespace))
        }))
        if len(best) == 1:
            return method, best, confidence, matched, (
                "exact" if same_compartment else "compartment_unresolved"
            )
        return method, best, confidence, matched, "ambiguous"

    name = " ".join((metabolite.name or "").lower().split())
    formula = (metabolite.formula or "").strip()
    charge = metabolite.charge
    candidates = []
    if name and formula and charge is not None:
        # The target metabolites are recovered from the populated identifier
        # indices. Entities without any identifier are intentionally ineligible
        # for this fallback because name/formula alone cannot establish identity.
        seen = {
            item for namespace_index in target_index.values()
            for values in namespace_index.values() for item in values
        }
        candidates = [
            item for item in seen
            if " ".join((item.name or "").lower().split()) == name
            and (item.formula or "").strip() == formula
            and item.charge == charge
            and _normalize_compartment(item.compartment or "") == ref_compartment
        ]
    ordered = sorted(candidates, key=lambda item: _canonical_rank(item, simulation_metabolite_ids))
    if len(ordered) == 1:
        return "formula_charge_compartment_name", ordered, "low", name, "exact"
    if ordered:
        return "formula_charge_compartment_name", ordered, "low", name, "ambiguous"
    return "none", [], "none", "", "unmapped"


def _scope_by_metabolite(
    rows: Sequence[Mapping[str, str]],
) -> dict[str, list[Mapping[str, str]]]:
    """Index task scope without asserting that a legacy candidate is identical.

    ``v01_candidate_id`` is an audit link, not an identity assertion.  In
    particular, the frozen scope deliberately links oleate to a conflicting
    legacy octadecenoate and triolein to a generic TAG pool so those relations
    remain visible.  Returning every linked row prevents a last-write-wins
    choice from silently converting either relation into an exact mapping.
    """

    indexed: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in rows:
        if row["v01_candidate_id"]:
            indexed[row["v01_candidate_id"]].append(row)
    return dict(indexed)


def _scope_identity_state(
    rows: Sequence[Mapping[str, str]],
) -> tuple[str, str, Mapping[str, str]]:
    """Return mapping status, conflict label and display scope for a target."""

    if not rows:
        return "exact", "none", {}
    statuses = {row["identity_status"] for row in rows}
    if "positional_conflict_with_v01" in statuses:
        row = next(
            item for item in rows
            if item["identity_status"] == "positional_conflict_with_v01"
        )
        return "stereo_positional_ambiguous", "positional_isomer", row
    if statuses.intersection({"generic_pool", "not_equivalent_to_generic_v01_pool"}):
        generic = next(
            (item for item in rows if item["identity_status"] == "generic_pool"),
            rows[0],
        )
        conflict = (
            "generic_pool_and_explicit_task_species_not_equivalent"
            if "not_equivalent_to_generic_v01_pool" in statuses
            else "generic_pool"
        )
        return "generic_pool", conflict, generic
    exact = next(
        (
            item for item in rows
            if item["identity_status"] in {
                "exact_structural_annotation",
                "exact_structure_but_legacy_name_ambiguous",
            }
        ),
        rows[0],
    )
    return "exact", "none", exact


def _direction(bounds: tuple[float, float]) -> str:
    lower, upper = bounds
    if lower < 0 < upper:
        return "reversible"
    if lower < 0 and upper <= 0:
        return "reverse"
    if lower >= 0 and upper > 0:
        return "forward"
    return "closed"


def _signature(stoichiometry: Mapping[str, float]) -> tuple[tuple[str, str], ...]:
    nonzero = [(key, float(value)) for key, value in stoichiometry.items() if abs(float(value)) > 1e-12]
    if not nonzero:
        return tuple()
    scale = min(abs(value) for _, value in nonzero)
    return tuple(sorted((key, format(value / scale, ".12g")) for key, value in nonzero))


def _target_reaction_index(model: Any) -> dict[tuple[tuple[str, str], ...], list[Any]]:
    index: dict[tuple[tuple[str, str], ...], list[Any]] = defaultdict(list)
    for reaction in model.reactions:
        index[_signature({metabolite.id: coefficient for metabolite, coefficient in reaction.metabolites.items()})].append(reaction)
    return index


def build_crosswalk(
    root: Path,
    full: Any,
    simulation: Any,
    species_scope: Sequence[Mapping[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, object]]:
    registry = {row["reference_id"]: row for row in read_tsv(root / "reports/hx308-v02-reference-models/reference_model_registry.tsv")}
    qc = {row["reference_id"]: row for row in read_tsv(root / "reports/hx308-v02-reference-models/reference_model_qc.tsv")}
    exclusions: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in read_tsv(root / "reports/hx308-v02-reference-models/reference_entity_exclusions.tsv"):
        exclusions[row["reference_id"]].add((row["entity_type"], row["entity_id"]))

    eligible = [reference_id for reference_id in registry if qc[reference_id]["crosswalk_eligible"] == "true"]
    target_index = _identifier_index(full)
    target_reactions = _target_reaction_index(full)
    simulation_metabolite_ids = {metabolite.id for metabolite in simulation.metabolites}
    scope = _scope_by_metabolite(species_scope)
    metabolite_rows: list[dict[str, str]] = []
    reaction_rows: list[dict[str, str]] = []
    unmapped_rows: list[dict[str, str]] = []
    conflicts: list[dict[str, str]] = []
    counts: dict[str, Counter[str]] = defaultdict(Counter)

    def add_conflict(reference_id: str, entity_type: str, entity_id: str, conflict_type: str, candidates: Sequence[str], basis: str, rationale: str) -> None:
        conflicts.append({
            "conflict_id": f"MAPC{len(conflicts) + 1:06d}",
            "reference_id": reference_id,
            "entity_type": entity_type,
            "entity_id": entity_id,
            "conflict_type": conflict_type,
            "candidate_hx308_ids": ";".join(sorted(candidates)),
            "evidence_basis": basis,
            "resolution_status": "unresolved",
            "simulation_gate": "blocked_until_resolved",
            "reviewer": "v02_blueprint_builder_policy",
            "review_date": FREEZE_DATE,
            "rationale": rationale,
        })

    for reference_id in eligible:
        row = registry[reference_id]
        model = _load_model(root / row["local_path"])
        comp_names = model.compartments or {}
        mapping: dict[str, Any] = {}
        mapping_status_by_metabolite: dict[str, str] = {}
        for metabolite in sorted(model.metabolites, key=lambda item: item.id):
            counts[reference_id]["metabolites_total"] += 1
            if ("metabolite", metabolite.id) in exclusions[reference_id]:
                counts[reference_id]["metabolites_excluded"] += 1
                unmapped_rows.append({
                    "reference_id": reference_id, "entity_type": "metabolite",
                    "entity_id": metabolite.id, "entity_name": metabolite.name or "",
                    "entity_status": "excluded_by_applicability_policy",
                    "reason_code": "phototrophic_or_forbidden_compartment",
                    "details": "Frozen reference_entity_exclusions.tsv",
                    "review_date": FREEZE_DATE,
                })
                continue
            method, candidates, confidence, matched, status = _match_metabolite(
                metabolite, target_index, simulation_metabolite_ids, comp_names
            )
            candidate = candidates[0] if len(candidates) == 1 else None
            scope_rows = scope.get(candidate.id if candidate else "", [])
            scope_status, scope_conflict, scope_row = _scope_identity_state(scope_rows)
            # Identity resolution and compartment resolution are orthogonal.
            # A generic or positional entity remains non-exact even when the
            # reference compartment also differs; ``compartment_status`` below
            # retains that second, independent conflict.
            if candidate and scope_status != "exact":
                status = scope_status
            mapping_status_by_metabolite[metabolite.id] = (
                status if candidate else ("conflict" if candidates else "unmapped")
            )
            if candidate is not None:
                # Reaction equivalence requires a compartment-resolved identity.
                # A chemistry-only candidate remains useful in the metabolite
                # crosswalk but must not enter a reaction signature.
                if status == "exact":
                    mapping[metabolite.id] = candidate
                counts[reference_id]["metabolites_mapped"] += 1
                counts[reference_id][f"metabolites_{status}"] += 1
                if status in {"stereo_positional_ambiguous", "generic_pool"}:
                    add_conflict(
                        reference_id,
                        "metabolite",
                        metabolite.id,
                        (
                            "stereo_or_positional_identity_ambiguous"
                            if status == "stereo_positional_ambiguous"
                            else "generic_pool_not_exact_identity"
                        ),
                        [candidate.id],
                        "task_scope_identity_status",
                        (
                            f"Legacy target {candidate.id} is linked to scope state "
                            f"{scope_conflict}; it cannot enter an exact reaction signature."
                        ),
                    )
            elif candidates:
                counts[reference_id]["metabolites_conflict"] += 1
                add_conflict(
                    reference_id, "metabolite", metabolite.id,
                    "multiple_canonical_candidates", [item.id for item in candidates], method,
                    "Identifier evidence does not resolve one HX308 canonical entity.",
                )
            else:
                counts[reference_id]["metabolites_unmapped"] += 1
                unmapped_rows.append({
                    "reference_id": reference_id, "entity_type": "metabolite",
                    "entity_id": metabolite.id, "entity_name": metabolite.name or "",
                    "entity_status": "unmapped", "reason_code": "no_unique_identifier_match",
                    "details": "Name-only matching is not accepted as a canonical identity.",
                    "review_date": FREEZE_DATE,
                })
            reference_compartment = _normalize_compartment(
                metabolite.compartment or "", comp_names.get(metabolite.compartment or "", "")
            )
            hx_compartment = _normalize_compartment(candidate.compartment or "") if candidate else ""
            metabolite_rows.append({
                "reference_id": reference_id,
                "reference_metabolite_id": metabolite.id,
                "reference_name": metabolite.name or "",
                "reference_compartment": reference_compartment,
                "reference_formula": metabolite.formula or "",
                "reference_charge": "" if metabolite.charge is None else str(metabolite.charge),
                "hx308_metabolite_id": candidate.id if candidate else "",
                "hx308_name": candidate.name or "" if candidate else "",
                "hx308_compartment": hx_compartment,
                "mapping_method": method,
                "mapping_confidence": confidence if candidate else "none",
                "mapping_status": status if candidate else ("conflict" if candidates else "unmapped"),
                "matched_identifier": matched,
                "identity_conflict": (
                    scope_conflict if candidate and scope_conflict != "none"
                    else "none" if candidate
                    else "multiple_candidates" if candidates else "no_match"
                ),
                "compartment_status": (
                    "exact" if candidate and reference_compartment == hx_compartment
                    else "unresolved" if candidate else "not_applicable"
                ),
                "lipid_class": scope_row.get("lipid_class", ""),
                "carbon_count": scope_row.get("carbon_count", ""),
                "double_bond_count": scope_row.get("double_bond_count", ""),
                "double_bond_positions": scope_row.get("double_bond_positions", ""),
                "configuration": scope_row.get("configuration", ""),
                "carrier_form": scope_row.get("carrier_form", ""),
                "sn_definition": scope_row.get("sn_definition", ""),
                "reviewer": "v02_blueprint_builder_policy",
                "review_date": FREEZE_DATE,
                "rationale": (
                    "Identifier-priority match; compartment evaluated independently."
                    if candidate else "No simulation-eligible identity decision."
                ),
            })

        for reaction in sorted(model.reactions, key=lambda item: item.id):
            counts[reference_id]["reactions_total"] += 1
            if ("reaction", reaction.id) in exclusions[reference_id]:
                counts[reference_id]["reactions_excluded"] += 1
                unmapped_rows.append({
                    "reference_id": reference_id, "entity_type": "reaction",
                    "entity_id": reaction.id, "entity_name": reaction.name or "",
                    "entity_status": "excluded_by_applicability_policy",
                    "reason_code": "phototrophic_or_forbidden_compartment",
                    "details": "Frozen reference_entity_exclusions.tsv",
                    "review_date": FREEZE_DATE,
                })
                continue
            missing = sorted(metabolite.id for metabolite in reaction.metabolites if metabolite.id not in mapping)
            unresolved_compartment_participants = sorted(
                identifier for identifier in missing
                if mapping_status_by_metabolite.get(identifier) == "compartment_unresolved"
            )
            target_candidates: list[Any] = []
            reverse_candidates: list[Any] = []
            if not missing:
                mapped_stoichiometry = {
                    mapping[metabolite.id].id: coefficient
                    for metabolite, coefficient in reaction.metabolites.items()
                }
                signature = _signature(mapped_stoichiometry)
                reverse_signature = _signature({key: -value for key, value in mapped_stoichiometry.items()})
                target_candidates = target_reactions.get(signature, [])
                reverse_candidates = target_reactions.get(reverse_signature, [])
            candidates = target_candidates or reverse_candidates
            target = candidates[0] if len(candidates) == 1 else None
            reversed_match = bool(reverse_candidates and not target_candidates)
            if target:
                counts[reference_id]["reactions_mapped"] += 1
                direction_status = (
                    "reverse_chemistry_requires_direction_review" if reversed_match
                    else "consistent" if _direction(reaction.bounds) == _direction(target.bounds)
                    else "bounds_conflict_requires_review"
                )
                mapping_status = "exact_stoichiometry"
            elif len(candidates) > 1:
                counts[reference_id]["reactions_conflict"] += 1
                direction_status = "unresolved"
                mapping_status = "conflict"
                add_conflict(
                    reference_id, "reaction", reaction.id,
                    "multiple_exact_stoichiometry_candidates", [item.id for item in candidates],
                    "normalized_complete_stoichiometry",
                    "Exact mapped stoichiometry is duplicated in the HX308 Full layer.",
                )
            else:
                counts[reference_id]["reactions_unmapped"] += 1
                if unresolved_compartment_participants:
                    counts[reference_id]["reactions_blocked_compartment_unresolved"] += 1
                direction_status = "not_evaluated"
                mapping_status = "unmapped"
                unmapped_rows.append({
                    "reference_id": reference_id, "entity_type": "reaction",
                    "entity_id": reaction.id, "entity_name": reaction.name or "",
                    "entity_status": "unmapped",
                    "reason_code": (
                        "compartment_unresolved_participant"
                        if unresolved_compartment_participants
                        else "participant_mapping_incomplete" if missing
                        else "no_exact_stoichiometry_match"
                    ),
                    "details": (
                        ";".join(unresolved_compartment_participants)
                        if unresolved_compartment_participants
                        else ";".join(missing) if missing
                        else "Complete mapped equation has no exact HX308 reaction."
                    ),
                    "review_date": FREEZE_DATE,
                })
            reaction_rows.append({
                "reference_id": reference_id,
                "reference_reaction_id": reaction.id,
                "reference_name": reaction.name or "",
                "hx308_reaction_id": target.id if target else "",
                "hx308_name": target.name or "" if target else "",
                "mapping_method": "normalized_complete_stoichiometry" if not missing else "none",
                "mapping_confidence": "high" if target else "none",
                "mapping_status": mapping_status,
                "identity_conflict": "none" if target else (
                    "duplicate_target" if candidates else "unmapped"
                ),
                "participant_mapping_status": (
                    "complete_compartment_resolved" if not missing
                    else "incomplete_compartment_unresolved" if unresolved_compartment_participants
                    else "incomplete"
                ),
                "stoichiometry_status": "exact" if target else "not_exact_or_not_evaluated",
                "proton_water_status": "included_in_exact_match" if target else "not_evaluated",
                "cofactor_carrier_status": "included_in_exact_match" if target else "not_evaluated",
                "direction_status": direction_status,
                "compartment_status": "included_in_participant_identity" if target else "not_evaluated",
                "boundary_status": (
                    "consistent" if target and bool(reaction.boundary) == bool(target.boundary)
                    else "conflict" if target else "not_evaluated"
                ),
                "reference_bounds": f"{reaction.lower_bound:g},{reaction.upper_bound:g}",
                "hx308_bounds": f"{target.lower_bound:g},{target.upper_bound:g}" if target else "",
                "target_modules": "",
                "reviewer": "v02_blueprint_builder_policy",
                "review_date": FREEZE_DATE,
                "rationale": (
                    "exact_participants_and_stoichiometry;direction_separate"
                    if target else "not_exact_identity"
                ),
            })

    reconciliation = {}
    for reference_id in eligible:
        c = counts[reference_id]
        metabolite_accounted = c["metabolites_mapped"] + c["metabolites_conflict"] + c["metabolites_unmapped"] + c["metabolites_excluded"]
        metabolite_status_accounted = sum(
            c[key] for key in (
                "metabolites_exact",
                "metabolites_compartment_unresolved",
                "metabolites_stereo_positional_ambiguous",
                "metabolites_generic_pool",
                "metabolites_conflict",
                "metabolites_unmapped",
                "metabolites_excluded",
            )
        )
        reaction_accounted = c["reactions_mapped"] + c["reactions_conflict"] + c["reactions_unmapped"] + c["reactions_excluded"]
        if (
            metabolite_accounted != c["metabolites_total"]
            or metabolite_status_accounted != c["metabolites_total"]
            or reaction_accounted != c["reactions_total"]
        ):
            raise ValueError(f"crosswalk reconciliation failed for {reference_id}")
        reconciliation[reference_id] = dict(c)
        reconciliation[reference_id]["metabolites_accounted"] = metabolite_accounted
        reconciliation[reference_id]["metabolite_status_accounted"] = metabolite_status_accounted
        reconciliation[reference_id]["reactions_accounted"] = reaction_accounted
    return metabolite_rows, reaction_rows, unmapped_rows, conflicts, {
        "eligible_reference_ids": eligible,
        "reconciliation": reconciliation,
    }


def _schema(
    table_rows: Mapping[str, tuple[Sequence[str], Sequence[Mapping[str, str]]]],
) -> dict[str, object]:
    primary_keys = {
        "lipid_species_scope.yaml": ["species_id"],
        "lipid_pathway_blueprint.tsv": ["blueprint_id"],
        "terpenoid_pathway_blueprint.tsv": ["blueprint_id"],
        "pathway_completion_matrix.tsv": ["blueprint_id"],
        "metabolite_crosswalk.tsv": ["reference_id", "reference_metabolite_id"],
        "reaction_crosswalk.tsv": ["reference_id", "reference_reaction_id"],
        "unmapped_reference_entities.tsv": ["reference_id", "entity_type", "entity_id"],
        "mapping_conflicts.tsv": ["conflict_id"],
    }
    return {
        "schema_version": "1.0.0",
        "tables": {
            name: {
                "fields": list(fields),
                "primary_key": primary_keys[name],
                "row_count": len(rows),
            }
            for name, (fields, rows) in table_rows.items()
        },
        "primary_keys": primary_keys,
        "foreign_keys": [
            {"from": "metabolite_crosswalk.tsv.reference_id", "to": "reports/hx308-v02-reference-models/reference_model_registry.tsv.reference_id"},
            {"from": "reaction_crosswalk.tsv.reference_id", "to": "reports/hx308-v02-reference-models/reference_model_registry.tsv.reference_id"},
            {"from": "mapping_conflicts.tsv.reference_id", "to": "reports/hx308-v02-reference-models/reference_model_registry.tsv.reference_id"},
            {"from": "unmapped_reference_entities.tsv.reference_id", "to": "reports/hx308-v02-reference-models/reference_model_registry.tsv.reference_id"},
        ],
        "missing_values": "Empty fields mean unavailable/not applicable only where the row status makes that explicit; never biological no-support.",
        "enums": {
            "lipid_pathway_blueprint.tsv.domain": ["lipid"],
            "terpenoid_pathway_blueprint.tsv.domain": ["terpenoid"],
            "pathway_completion_matrix.tsv.domain": ["lipid", "terpenoid"],
            "lipid_pathway_blueprint.tsv.required_for_v02": ["false", "true"],
            "terpenoid_pathway_blueprint.tsv.required_for_v02": ["false", "true"],
            "pathway_completion_matrix.tsv.required_for_v02": ["false", "true"],
            "lipid_pathway_blueprint.tsv.binding_selector_kind": ["documented_gap", "explicit_reaction_ids", "lipid_override_type"],
            "terpenoid_pathway_blueprint.tsv.binding_selector_kind": ["explicit_reaction_ids"],
            "lipid_pathway_blueprint.tsv.binding_status": ["frozen_accounting_binding", "frozen_candidate_binding", "network_gap"],
            "terpenoid_pathway_blueprint.tsv.binding_status": ["frozen_candidate_binding"],
            "lipid_pathway_blueprint.tsv.completion_status": ["network_gap", "represented_active_balanced_candidate", "represented_active_gate_incomplete", "represented_inactive_or_full_only"],
            "terpenoid_pathway_blueprint.tsv.completion_status": ["network_gap", "represented_active_balanced_candidate", "represented_active_gate_incomplete", "represented_inactive_or_full_only"],
            "pathway_completion_matrix.tsv.completion_status": ["network_gap", "represented_active_balanced_candidate", "represented_active_gate_incomplete", "represented_inactive_or_full_only"],
            "lipid_species_scope.yaml.evidence_resolution": ["reference_defined_task_species", "hypothesis"],
            "lipid_species_scope.yaml.required_for_v02_task": ["false", "true"],
            "lipid_species_scope.yaml.identity_status": ["exact_structural_annotation", "positional_conflict_with_v01", "new_explicit_isomer", "exact_structure_but_legacy_name_ambiguous", "not_equivalent_to_generic_v01_pool", "generic_pool"],
            "lipid_pathway_blueprint.tsv.identity_gate": ["unique_small_molecule", "chain_specific_or_conserved_aggregate", "domain_architecture", "chain_specific", "position_specific", "explicit_task_species", "conserved_aggregate", "class_or_explicit_task_species", "resource_accounting"],
            "terpenoid_pathway_blueprint.tsv.identity_gate": ["unique_small_molecule", "chain_specific", "stereo_specific"],
            "lipid_pathway_blueprint.tsv.direction_gate": ["resolved", "unresolved_until_supported"],
            "terpenoid_pathway_blueprint.tsv.direction_gate": ["resolved", "unresolved_until_supported"],
            "lipid_pathway_blueprint.tsv.gpr_gate": ["applicable", "complex_or_fusion", "system_complex", "complex_or_isozyme"],
            "terpenoid_pathway_blueprint.tsv.gpr_gate": ["applicable"],
            "lipid_pathway_blueprint.tsv.transport_gate": ["not_applicable", "as_needed", "required", "required_if_compartment_split", "required_if_er"],
            "terpenoid_pathway_blueprint.tsv.transport_gate": ["not_applicable", "as_needed", "required_if_er"],
            "lipid_pathway_blueprint.tsv.review_status": ["candidate_set_frozen_requires_v02_hard_gate_adjudication"],
            "terpenoid_pathway_blueprint.tsv.review_status": ["candidate_set_frozen_requires_v02_hard_gate_adjudication"],
            "pathway_completion_matrix.tsv.remaining_gate": ["reaction_identity_direction_gpr_compartment_transport_network_safety", "network_completion_and_all_hard_gates"],
            "metabolite_crosswalk.tsv.mapping_status": [
                "exact", "compartment_unresolved", "stereo_positional_ambiguous",
                "generic_pool", "conflict", "unmapped",
            ],
            "metabolite_crosswalk.tsv.mapping_confidence": ["high", "medium_high", "medium", "low", "none"],
            "metabolite_crosswalk.tsv.identity_conflict": ["none", "multiple_candidates", "no_match", "positional_isomer", "generic_pool", "generic_pool_and_explicit_task_species_not_equivalent"],
            "metabolite_crosswalk.tsv.compartment_status": ["exact", "unresolved", "not_applicable"],
            "reaction_crosswalk.tsv.mapping_status": ["exact_stoichiometry", "conflict", "unmapped"],
            "reaction_crosswalk.tsv.mapping_confidence": ["high", "none"],
            "reaction_crosswalk.tsv.identity_conflict": ["none", "duplicate_target", "unmapped"],
            "reaction_crosswalk.tsv.participant_mapping_status": ["complete_compartment_resolved", "incomplete", "incomplete_compartment_unresolved"],
            "reaction_crosswalk.tsv.stoichiometry_status": ["exact", "not_exact_or_not_evaluated"],
            "reaction_crosswalk.tsv.proton_water_status": ["included_in_exact_match", "not_evaluated"],
            "reaction_crosswalk.tsv.cofactor_carrier_status": ["included_in_exact_match", "not_evaluated"],
            "reaction_crosswalk.tsv.direction_status": ["consistent", "bounds_conflict_requires_review", "reverse_chemistry_requires_direction_review", "unresolved", "not_evaluated"],
            "reaction_crosswalk.tsv.compartment_status": ["included_in_participant_identity", "not_evaluated"],
            "reaction_crosswalk.tsv.boundary_status": ["consistent", "conflict", "not_evaluated"],
            "unmapped_reference_entities.tsv.entity_type": ["metabolite", "reaction"],
            "unmapped_reference_entities.tsv.entity_status": ["unmapped", "excluded_by_applicability_policy"],
            "unmapped_reference_entities.tsv.reason_code": ["no_unique_identifier_match", "participant_mapping_incomplete", "compartment_unresolved_participant", "no_exact_stoichiometry_match", "phototrophic_or_forbidden_compartment"],
            "mapping_conflicts.tsv.entity_type": ["metabolite", "reaction"],
            "mapping_conflicts.tsv.conflict_type": ["multiple_canonical_candidates", "multiple_exact_stoichiometry_candidates", "stereo_or_positional_identity_ambiguous", "generic_pool_not_exact_identity"],
            "mapping_conflicts.tsv.resolution_status": ["unresolved"],
            "mapping_conflicts.tsv.simulation_gate": ["blocked_until_resolved"],
        },
    }


def build_blueprint_bundle(root: Path, output_dir: Path) -> dict[str, object]:
    species = read_tsv(root / "config/hx308_v02_lipid_species.tsv")
    blueprint = read_tsv(root / "config/hx308_v02_pathway_blueprint.tsv")
    validate_species_scope(species)
    validate_blueprint(blueprint)
    full_path = root / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    simulation_path = root / "models/hx308/stage1/v0.1/models/iHX308-GEM-v0.1-simulation-ready.json"
    full = load_json_model(full_path)
    simulation = load_json_model(simulation_path)

    lipid, terpenoid, matrix = build_pathway_blueprints(
        root, blueprint, full, simulation
    )
    metabolite_rows, reaction_rows, unmapped, conflicts, reconciliation = build_crosswalk(
        root, full, simulation, species
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    write_json(output_dir / "lipid_species_scope.yaml", _scope_document(species))
    blueprint_fields = tuple(lipid[0])
    write_tsv(output_dir / "lipid_pathway_blueprint.tsv", blueprint_fields, lipid)
    write_tsv(output_dir / "terpenoid_pathway_blueprint.tsv", blueprint_fields, terpenoid)
    write_tsv(output_dir / "pathway_completion_matrix.tsv", tuple(matrix[0]), matrix)
    write_tsv(output_dir / "metabolite_crosswalk.tsv", METABOLITE_FIELDS, metabolite_rows)
    write_tsv(output_dir / "reaction_crosswalk.tsv", REACTION_FIELDS, reaction_rows)
    write_tsv(output_dir / "unmapped_reference_entities.tsv", UNMAPPED_FIELDS, unmapped)
    write_tsv(output_dir / "mapping_conflicts.tsv", CONFLICT_FIELDS, conflicts)
    schema_tables = {
        "lipid_species_scope.yaml": (tuple(species[0]), species),
        "lipid_pathway_blueprint.tsv": (blueprint_fields, lipid),
        "terpenoid_pathway_blueprint.tsv": (blueprint_fields, terpenoid),
        "pathway_completion_matrix.tsv": (tuple(matrix[0]), matrix),
        "metabolite_crosswalk.tsv": (METABOLITE_FIELDS, metabolite_rows),
        "reaction_crosswalk.tsv": (REACTION_FIELDS, reaction_rows),
        "unmapped_reference_entities.tsv": (UNMAPPED_FIELDS, unmapped),
        "mapping_conflicts.tsv": (CONFLICT_FIELDS, conflicts),
    }
    write_json(output_dir / "blueprint_crosswalk_schema.json", _schema(schema_tables))

    readme = f"""# iHX308 v0.2 lipid/terpenoid blueprint and chemical crosswalk

This bundle freezes Step 3 and Step 4 of the v0.2 protocol. It contains
{len(species)} lipid-scope entries, {len(lipid)} lipid blueprint steps,
{len(terpenoid)} terpenoid steps, and entity-level crosswalks for
{len(reconciliation['eligible_reference_ids'])} QA-eligible reference artifacts.

No HX308 lipidomics input is frozen. Therefore all exact task lipids are marked
`reference_defined_task_species` or `hypothesis`; none are called measured.
The old generic TAG/DAG/PA pools remain class-level candidates and cannot satisfy
an exact task. Positional-isomer and generic-pool links have dedicated statuses,
appear in the conflict ledger, and never enter an exact reaction signature. n-3
and n-6 DPA are separate canonical scope entries.

Crosswalk priority is structure, ChEBI, MetaNetX, Rhea, KEGG, BiGG, then a
low-confidence formula/charge/compartment/name fallback. Direction and boundary
semantics are audited independently. Excluded phototrophic entities never enter
the crosswalk, and every eligible reference entity reconciles independently as
exact, positional/stereo-ambiguous, generic-pool, compartment-unresolved,
conflicted, unmapped, or excluded.

Rebuild with:

```bash
python scripts/build_hx308_v02_blueprint.py
```
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")

    artifacts = {}
    for path in sorted(output_dir.iterdir()):
        if path.name == "blueprint_crosswalk_manifest.json":
            continue
        artifacts[path.name] = {"sha256": sha256(path), "bytes": path.stat().st_size}
    counts = {
        "lipid_species": len(species),
        "explicit_lipid_species": sum(row["identity_status"] != "generic_pool" for row in species),
        "required_task_species": sum(row["required_for_v02_task"] == "true" for row in species),
        "lipid_blueprint_steps": len(lipid),
        "terpenoid_blueprint_steps": len(terpenoid),
        "network_gaps": sum(row["completion_status"] == "network_gap" for row in matrix),
        "metabolite_crosswalk_rows": len(metabolite_rows),
        "mapped_metabolites": sum(bool(row["hx308_metabolite_id"]) for row in metabolite_rows),
        "metabolite_mapping_status_counts": dict(sorted(Counter(
            row["mapping_status"] for row in metabolite_rows
        ).items())),
        "reaction_crosswalk_rows": len(reaction_rows),
        "mapped_reactions": sum(bool(row["hx308_reaction_id"]) for row in reaction_rows),
        "reaction_mapping_status_counts": dict(sorted(Counter(
            row["mapping_status"] for row in reaction_rows
        ).items())),
        "unmapped_or_excluded_entities": len(unmapped),
        "mapping_conflicts": len(conflicts),
    }
    manifest: dict[str, object] = {
        "schema_version": "1.0.0",
        "freeze_date": FREEZE_DATE,
        "qa_status": "PASS",
        "build_command": "python scripts/build_hx308_v02_blueprint.py",
        "inputs": {
            str(full_path.relative_to(root)): sha256(full_path),
            str(simulation_path.relative_to(root)): sha256(simulation_path),
            "config/hx308_v02_lipid_species.tsv": sha256(root / "config/hx308_v02_lipid_species.tsv"),
            "config/hx308_v02_pathway_blueprint.tsv": sha256(root / "config/hx308_v02_pathway_blueprint.tsv"),
            "config/hx308_v02_blueprint_reaction_bindings.tsv": sha256(root / "config/hx308_v02_blueprint_reaction_bindings.tsv"),
            "config/hx308_stage1_lipid_overrides.tsv": sha256(root / "config/hx308_stage1_lipid_overrides.tsv"),
            "reports/hx308-v02-reference-models/reference_model_manifest.json": sha256(root / "reports/hx308-v02-reference-models/reference_model_manifest.json"),
        },
        "counts": counts,
        "reference_reconciliation": reconciliation,
        "artifacts": artifacts,
        "environment": {
            "python": platform.python_version(),
            "cobra": importlib.metadata.version("cobra"),
            "libsbml": importlib.metadata.version("python-libsbml"),
        },
        "claims": {
            "hx308_lipidomics_available": False,
            "reference_species_are_hx308_measurements": False,
            "direction_inherited_from_undirected_mapping": False,
            "name_only_high_confidence_mapping_allowed": False,
            "generic_or_positional_mapping_enters_reaction_signature": False,
        },
    }
    write_json(output_dir / "blueprint_crosswalk_manifest.json", manifest)
    return manifest
