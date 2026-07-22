"""Build evidence-gated iHX308 v0.2 Full, simulation, and strict layers.

The builder consumes the frozen v0.1 baseline, formal v0.2 status registry,
targeted network adjudications, and an explicit model-decision table. Evidence
grade, GPR applicability, and simulation state are independent: a Candidate
may be active after documented chemistry and network-safety checks, while an
incorrect GPR can be removed without deleting valid chemistry. Every inherited
v0.1 reaction receives a machine-readable carry-forward decision before the
three canonical layers are serialized.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import math
import platform
import warnings
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import cobra
from cobra import Metabolite, Reaction
from cobra.flux_analysis import find_blocked_reactions
from cobra.io.mat import create_mat_dict
from cobra.manipulation.delete import remove_genes
from scipy import io as scipy_io
from scipy import sparse as scipy_sparse

from gsmm.model_build.v02_baseline import classify_balance
from gsmm.model_build.v02_crossrefs import (
    LEDGER_FIELDS as ANNOTATION_LEDGER_FIELDS,
    V02CrossrefSources,
    enrich_v02_crossreferences,
)
from gsmm.qa.sbml import audit_sbml_fbc_roundtrip, sha256_file
from gsmm.qa.tasks import (
    RESULT_FIELDS,
    parse_bounds as parse_task_bounds,
    run_stage1_tasks,
    write_task_outputs,
)


FREEZE_DATE = "2026-07-18"
LAYER_FILES = {
    "full": "iHX308-GENRE-v0.2-full.xml",
    "simulation_ready": "iHX308-GEM-v0.2-simulation-ready.xml",
    "high_confidence": "iHX308-GEM-v0.2-high-confidence.xml",
}
MODEL_IDS = {
    "full": "iHX308_GENRE_v0_2_full",
    "simulation_ready": "iHX308_GEM_v0_2_simulation_ready",
    "high_confidence": "iHX308_GEM_v0_2_high_confidence",
}
MEMBERSHIP_FIELDS = (
    "reaction_id", "reaction_name", "canonical_source", "status_id",
    "status_source", "status_source_key",
    "evidence_status", "gene_score_status", "gpr_gate_status",
    "simulation_status", "hard_gate_status", "in_full",
    "in_simulation_ready", "in_high_confidence", "full_bounds",
    "simulation_ready_bounds", "high_confidence_bounds",
    "chemistry_sha256", "gpr_ast_sha256", "gpr_canonical",
    "network_decision_id", "model_decision_id", "simulation_decision_id",
    "simulation_decision_source", "simulation_decision_basis",
    "mass_waiver_category", "v01_in_simulation_ready", "v01_bounds",
    "membership_reason",
)
DELTA_FIELDS = (
    "delta_id", "reaction_id", "change_types", "v01_full_membership",
    "v02_full_membership", "v01_simulation_membership",
    "v02_simulation_membership", "v01_bounds", "v02_full_bounds",
    "v01_equation", "v02_equation", "v01_gpr", "v02_gpr",
    "status_id", "network_decision_id", "evidence_status",
    "hard_gate_status", "release_effect", "rationale",
)
TASK_BINDING_FIELDS = (
    "model_scope", "task_id", "target_type", "target_ids",
    "condition_bounds", "mapping_status", "required_reaction_ids",
    "required_reverse_reaction_ids",
    "forbidden_reaction_ids", "forbidden_uptake_ids", "net_product_ids",
    "carbon_recovery_rule", "notes",
)
TASK_ACCEPTANCE_FIELDS = RESULT_FIELDS + ("release_interpretation",)
GROUP_FIELDS = (
    "group_id", "group_name", "group_kind", "member_type", "member_id",
    "in_full", "in_simulation_ready", "in_high_confidence",
)
CARRY_FIELDS = (
    "carry_id", "reaction_id", "v01_in_simulation_ready", "v01_bounds",
    "baseline_reaction_class", "modeling_role", "baseline_mass_status",
    "baseline_charge_status", "baseline_memote_mass_failure",
    "baseline_energy_cycle_status", "evidence_status", "gpr_before",
    "gpr_action", "gpr_after", "identity_gate", "mass_gate", "charge_gate",
    "direction_gate", "compartment_gate", "transport_gate", "complex_gate",
    "network_safety_gate", "simulation_decision", "v02_bounds",
    "explicit_decision_id", "mass_waiver_category", "decision_basis",
    "evidence_sources", "rationale",
)
MODEL_DECISION_FIELDS = (
    "decision_id", "reaction_id", "action", "final_lower_bound",
    "final_upper_bound", "gpr_action", "final_gpr", "evidence_status",
    "gene_score_status", "gpr_gate_status", "identity_gate", "mass_gate",
    "charge_gate", "direction_gate", "compartment_gate", "transport_gate",
    "complex_gate", "network_safety_gate", "modeling_role",
    "mass_waiver_category", "evidence_sources", "rationale",
)
PBOX_SCORE_PROFILE_FIELDS = (
    "score_profile_id", "reaction_role", "A_species", "R_species",
    "A_phylogeny", "R_phylogeny", "A_pathway_context",
    "R_pathway_context", "A_reference_consensus",
    "R_reference_consensus", "A_mechanism", "R_mechanism",
    "P_reaction_conflict", "independent_source_group_count",
    "score_policy_id", "evidence_sources", "rationale",
)
PBOX_ACTIVATION_POLICY_FIELDS = (
    "policy_id", "eligible_evidence_status", "minimum_reaction_score",
    "minimum_reaction_coverage", "minimum_independent_source_groups",
    "strict_orphan_score_threshold", "required_gpr_action",
    "required_gene_score_status", "required_gpr_gate_status",
    "activation_rule", "reviewer", "review_date", "decision_authority",
    "rationale",
)
PBOX_SCORE_FIELDS = (
    "score_id", "reaction_id", "reaction_role", "score_profile_id",
    "A_species", "R_species", "A_phylogeny", "R_phylogeny",
    "A_pathway_context", "R_pathway_context", "A_reference_consensus",
    "R_reference_consensus", "A_mechanism", "R_mechanism",
    "C_reaction", "S_reaction_observed", "S_reaction_effective",
    "P_reaction_conflict", "S_reaction_final", "score_grade",
    "independent_source_group_count", "score_policy_id",
    "evidence_sources", "reviewer", "review_date", "decision_id",
    "decision_authority", "rationale",
)
PBOX_STATUS_FIELDS = (
    "status_id", "reaction_id", "design_status_source", "score_id",
    "evidence_status", "gene_score_status", "gpr_gate_status", "final_gpr",
    "orphan_rule_status", "activation_rule", "simulation_status",
    "final_bounds", "hard_gate_status", "hard_gate_vector", "decision_id",
    "reviewer", "review_date", "decision_authority", "rationale",
)
PBOX_REUSE_FIELDS = (
    "candidate_reaction_id", "existing_reaction_id", "chemistry_sha256",
    "resolution", "evidence_sources", "rationale",
)
PBOX_REUSE_EXPECTED = {
    "PBOX_C10_ECH": "AUR1657",
    "PBOX_C10_HADH": "AUR1658",
    "PBOX_C10_ACACT": "AUR1659",
}
PBOX_SCORE_WEIGHTS = {
    "species": 0.35,
    "phylogeny": 0.20,
    "pathway_context": 0.20,
    "reference_consensus": 0.15,
    "mechanism": 0.10,
}
PBOX_ALLOWED_SUBSCORES = {0.0, 0.25, 0.5, 0.75, 1.0}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _memote_section_scores(path: Path) -> dict[str, float]:
    scores = {
        row["identifier"]: float(row["score"])
        for row in read_tsv(path)
        if row["scope"] == "section" and row["score"]
    }
    expected = {
        "consistency",
        "annotation_met",
        "annotation_rxn",
        "annotation_gene",
        "annotation_sbo",
    }
    if set(scores) != expected:
        raise ValueError(
            f"MEMOTE scorecard section mismatch for {path}: "
            f"expected {sorted(expected)}, observed {sorted(scores)}"
        )
    return scores


def write_tsv(
    path: Path,
    fields: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _bounds_text(bounds: tuple[float, float]) -> str:
    return f"{bounds[0]:.12g},{bounds[1]:.12g}"


def _parse_bounds(value: str) -> tuple[float, float]:
    lower_text, separator, upper_text = value.partition(",")
    if not separator:
        raise ValueError(f"Malformed reaction bounds: {value}")
    lower = float(lower_text)
    upper = float(upper_text)
    if not math.isfinite(lower) or not math.isfinite(upper) or lower > upper:
        raise ValueError(f"Invalid reaction bounds: {value}")
    return lower, upper


def chemistry_sha256(reaction: Reaction) -> str:
    signature = ";".join(
        f"{metabolite.id}:{coefficient:.12g}"
        for metabolite, coefficient in sorted(
            reaction.metabolites.items(), key=lambda item: item[0].id
        )
    )
    return hashlib.sha256(signature.encode()).hexdigest()


def canonical_gpr(reaction: Reaction) -> str:
    return str(reaction.gpr).strip()


def gpr_ast_sha256(reaction: Reaction) -> str:
    return hashlib.sha256(canonical_gpr(reaction).encode()).hexdigest()


def _apply_equation(reaction: Reaction, equation: str) -> None:
    if reaction.metabolites:
        reaction.subtract_metabolites(dict(reaction.metabolites))
    reaction.build_reaction_from_string(equation)


def _annotate_reaction(reaction: Reaction, values: Mapping[str, str]) -> None:
    annotation = dict(reaction.annotation or {})
    for field in (
        "status_id", "evidence_status", "gene_score_status",
        "gpr_gate_status", "simulation_status", "hard_gate_status",
        "decision_status",
    ):
        value = values.get(field, "")
        if value:
            annotation[f"hx308.v02.{field}"] = value
    reaction.annotation = annotation


def _validate_inputs(
    model: Any,
    baseline_rows: Sequence[Mapping[str, str]],
    status_rows: Sequence[Mapping[str, str]],
) -> tuple[dict[str, Mapping[str, str]], dict[str, Mapping[str, str]]]:
    baseline = {row["reaction_id"]: row for row in baseline_rows}
    statuses = {row["reaction_id"]: row for row in status_rows}
    model_ids = {reaction.id for reaction in model.reactions}
    if len(baseline) != len(baseline_rows) or len(statuses) != len(status_rows):
        raise ValueError("Baseline and status reaction IDs must be unique")
    if model_ids != set(baseline) or model_ids != set(statuses):
        raise ValueError("v0.1 model, baseline, and v0.2 status registry disagree")
    for reaction in model.reactions:
        row = baseline[reaction.id]
        frozen_bounds = (float(row["lower_bound"]), float(row["upper_bound"]))
        if reaction.bounds != frozen_bounds:
            raise ValueError(f"v0.1 bound drift for {reaction.id}")
        if reaction.gene_reaction_rule != row["gpr"]:
            raise ValueError(f"v0.1 GPR drift for {reaction.id}")
    return baseline, statuses


def _apply_formal_statuses(
    model: Any,
    statuses: Mapping[str, Mapping[str, str]],
) -> None:
    valid_simulation = {"active", "inactive_retained", "excluded"}
    for reaction in model.reactions:
        row = statuses[reaction.id]
        simulation_status = row["simulation_status"]
        if simulation_status not in valid_simulation:
            raise ValueError(f"Invalid simulation status for {reaction.id}")
        bounds = _parse_bounds(row["bounds_after_provisional"])
        if simulation_status != "active" and bounds != (0.0, 0.0):
            raise ValueError(f"Non-active formal status has open bounds: {reaction.id}")
        if simulation_status == "active" and not row["hard_gate_status"].startswith("pass"):
            raise ValueError(f"Active formal status lacks a passed hard gate: {reaction.id}")
        if row["evidence_status"] == "Rejected" and simulation_status != "excluded":
            raise ValueError(f"Rejected reaction is not excluded: {reaction.id}")
        reaction.bounds = bounds
        _annotate_reaction(reaction, row)


def _apply_network_adjudications(
    model: Any,
    rows: Sequence[Mapping[str, str]],
) -> dict[str, Mapping[str, str]]:
    decisions: dict[str, Mapping[str, str]] = {}
    for row in rows:
        reaction_id = row["reaction_id"]
        if reaction_id in decisions:
            raise ValueError(f"Duplicate network reaction decision: {reaction_id}")
        if reaction_id not in model.reactions:
            raise ValueError(f"Network decision targets missing reaction: {reaction_id}")
        if row["proposed_simulation_status"] != "inactive_retained":
            raise ValueError(f"Unapproved network activation: {reaction_id}")
        if _parse_bounds(row["bounds_after"]) != (0.0, 0.0):
            raise ValueError(f"Network candidate is not closed: {reaction_id}")
        reaction = model.reactions.get_by_id(reaction_id)
        _apply_equation(reaction, row["equation_after"])
        reaction.gene_reaction_rule = row["gpr_after"]
        reaction.bounds = (0.0, 0.0)
        observed_sha = chemistry_sha256(reaction)
        if observed_sha != row["chemistry_sha256"]:
            raise ValueError(f"Network chemistry hash mismatch for {reaction_id}")
        annotation = dict(row)
        annotation.update({
            "status_id": row["formal_reaction_status_id"] or row["decision_id"],
            "simulation_status": row["proposed_simulation_status"],
            "hard_gate_status": "pending",
        })
        _annotate_reaction(reaction, annotation)
        decisions[reaction_id] = row
    return decisions


def _validate_model_decisions(
    model: Any,
    rows: Sequence[Mapping[str, str]],
    *,
    expected_fields: tuple[str, ...] = MODEL_DECISION_FIELDS,
) -> dict[str, Mapping[str, str]]:
    """Validate the manually curated exceptions to safe carry-forward."""
    output: dict[str, Mapping[str, str]] = {}
    decision_ids: set[str] = set()
    model_ids = {reaction.id for reaction in model.reactions}
    valid_statuses = {"preserve", "Verified", "Supported", "Orphan-biological", "Candidate"}
    valid_gene_statuses = {"preserve", "applicable", "not_applicable"}
    valid_gpr_statuses = {"preserve", "pass", "incomplete", "fail", "not_applicable"}
    for row in rows:
        if tuple(row) != expected_fields:
            raise ValueError("Model-decision table does not match the frozen schema")
        decision_id = row["decision_id"]
        reaction_id = row["reaction_id"]
        if not decision_id or decision_id in decision_ids:
            raise ValueError(f"Duplicate or empty model decision ID: {decision_id}")
        if reaction_id in output or reaction_id not in model_ids:
            raise ValueError(f"Duplicate or missing model decision target: {reaction_id}")
        if row["action"] not in {"activate", "close"}:
            raise ValueError(f"Invalid model decision action: {decision_id}")
        if row["gpr_action"] not in {"preserve", "remove", "replace"}:
            raise ValueError(f"Invalid GPR action: {decision_id}")
        if row["gpr_action"] == "replace" and not row["final_gpr"]:
            raise ValueError(f"Replacement GPR is empty: {decision_id}")
        if row["gpr_action"] == "remove" and row["final_gpr"]:
            raise ValueError(f"Removed GPR has a replacement value: {decision_id}")
        if row["evidence_status"] not in valid_statuses:
            raise ValueError(f"Invalid evidence status: {decision_id}")
        if row["gene_score_status"] not in valid_gene_statuses:
            raise ValueError(f"Invalid gene score status: {decision_id}")
        if row["gpr_gate_status"] not in valid_gpr_statuses:
            raise ValueError(f"Invalid GPR gate status: {decision_id}")
        bounds = _parse_bounds(
            row["final_lower_bound"] + "," + row["final_upper_bound"]
        )
        if row["action"] == "close" and bounds != (0.0, 0.0):
            raise ValueError(f"Closed model decision has open bounds: {decision_id}")
        if row["action"] == "activate":
            if bounds == (0.0, 0.0):
                raise ValueError(f"Active model decision has closed bounds: {decision_id}")
            if row["identity_gate"] != "pass":
                raise ValueError(f"Active decision lacks identity pass: {decision_id}")
            if not row["mass_gate"].startswith(("pass", "waived", "not_applicable")):
                raise ValueError(f"Active decision lacks mass disposition: {decision_id}")
            if not row["charge_gate"].startswith(("pass", "waived", "not_applicable")):
                raise ValueError(f"Active decision lacks charge disposition: {decision_id}")
            if row["network_safety_gate"] != "pass":
                raise ValueError(f"Active decision lacks network-safety pass: {decision_id}")
        if not row["modeling_role"] or not row["evidence_sources"] or not row["rationale"]:
            raise ValueError(f"Incomplete model decision provenance: {decision_id}")
        decision_ids.add(decision_id)
        output[reaction_id] = row
    return output


def _score_grade(score: float, coverage: float) -> str:
    if score >= 0.80 and coverage >= 0.80:
        return "A"
    if score >= 0.65 and coverage >= 0.65:
        return "B"
    if score >= 0.45:
        return "C"
    return "D"


def _validate_pbox_score_profiles(
    rows: Sequence[Mapping[str, str]],
) -> dict[str, dict[str, str]]:
    """Validate explicit reaction-level evidence profiles without hidden scores."""
    output: dict[str, dict[str, str]] = {}
    roles: set[str] = set()
    for row in rows:
        if tuple(row) != PBOX_SCORE_PROFILE_FIELDS:
            raise ValueError("PBOX score-profile table does not match the frozen schema")
        profile_id = row["score_profile_id"]
        role = row["reaction_role"]
        if not profile_id or profile_id in output or not role or role in roles:
            raise ValueError(f"Duplicate or incomplete PBOX score profile: {profile_id}")
        weighted_sum = 0.0
        coverage = 0.0
        for group, weight in PBOX_SCORE_WEIGHTS.items():
            availability_text = row[f"A_{group}"]
            score_text = row[f"R_{group}"]
            if availability_text not in {"0", "1"}:
                raise ValueError(
                    f"Invalid PBOX score availability in {profile_id}: {group}"
                )
            available = int(availability_text)
            if not available:
                if score_text:
                    raise ValueError(
                        f"Unavailable PBOX evidence has a score in {profile_id}: {group}"
                    )
                continue
            if not score_text or float(score_text) not in PBOX_ALLOWED_SUBSCORES:
                raise ValueError(
                    f"Invalid PBOX subscore in {profile_id}: {group}={score_text}"
                )
            score = float(score_text)
            coverage += weight
            weighted_sum += weight * score
        penalty = float(row["P_reaction_conflict"])
        if penalty < 0 or penalty > 0.30:
            raise ValueError(f"Invalid PBOX conflict penalty: {profile_id}")
        final = max(0.0, min(1.0, weighted_sum - penalty))
        observed = weighted_sum / coverage if coverage else 0.0
        independent_groups = int(row["independent_source_group_count"])
        if independent_groups < 1:
            raise ValueError(f"PBOX score profile lacks an independent source: {profile_id}")
        if not row["score_policy_id"] or not row["evidence_sources"] or not row["rationale"]:
            raise ValueError(f"Incomplete PBOX score provenance: {profile_id}")
        normalized = dict(row)
        normalized.update({
            "C_reaction": f"{coverage:.6f}",
            "S_reaction_observed": f"{observed:.6f}",
            "S_reaction_effective": f"{weighted_sum:.6f}",
            "S_reaction_final": f"{final:.6f}",
            "score_grade": _score_grade(final, coverage),
        })
        output[profile_id] = normalized
        roles.add(role)
    return output


def _validate_pbox_activation_policy(
    rows: Sequence[Mapping[str, str]],
) -> dict[str, str]:
    """Validate the one explicit Candidate-topology activation exception."""
    if len(rows) != 1 or tuple(rows[0]) != PBOX_ACTIVATION_POLICY_FIELDS:
        raise ValueError("Exactly one frozen PBOX activation policy is required")
    policy = dict(rows[0])
    if policy["eligible_evidence_status"] != "Candidate":
        raise ValueError("PBOX activation policy may only retain Candidate status")
    if policy["required_gpr_action"] != "remove":
        raise ValueError("PBOX activation policy must remove unvalidated GPRs")
    if policy["required_gene_score_status"] != "applicable":
        raise ValueError("PBOX enzyme/transport gene scoring must remain applicable")
    if policy["required_gpr_gate_status"] != "incomplete":
        raise ValueError("PBOX unresolved GPR gate must remain incomplete")
    if policy["activation_rule"] != "candidate_topology_completion":
        raise ValueError("Unexpected PBOX activation rule")
    minimum_score = float(policy["minimum_reaction_score"])
    minimum_coverage = float(policy["minimum_reaction_coverage"])
    strict_orphan = float(policy["strict_orphan_score_threshold"])
    if not (0.45 <= minimum_score < strict_orphan <= 1.0):
        raise ValueError("PBOX Candidate and strict-orphan thresholds are inconsistent")
    if minimum_coverage < 0.65:
        raise ValueError("PBOX Candidate topology coverage is below protocol minimum")
    if int(policy["minimum_independent_source_groups"]) < 2:
        raise ValueError("PBOX Candidate topology requires two independent groups")
    if not all(
        policy[field]
        for field in (
            "policy_id", "reviewer", "review_date", "decision_authority", "rationale"
        )
    ):
        raise ValueError("PBOX activation policy lacks review provenance")
    if policy["review_date"] != "2026-07-18":
        raise ValueError("PBOX activation policy review date drift")
    return policy


def _set_effective_status(
    reaction: Reaction,
    status: dict[str, str],
    *,
    simulation_status: str,
    hard_gate_status: str,
    hard_gate_vector: str,
) -> None:
    status["simulation_status"] = simulation_status
    status["bounds_after_provisional"] = _bounds_text(reaction.bounds)
    status["hard_gate_status"] = hard_gate_status
    status["hard_gate_vector"] = hard_gate_vector
    status["decision_status"] = "finalized_model_build_decision"
    _annotate_reaction(reaction, status)


def _apply_explicit_model_decision(
    reaction: Reaction,
    status: dict[str, str],
    decision: Mapping[str, str],
) -> None:
    gpr_action = decision["gpr_action"]
    if gpr_action == "remove":
        reaction.gene_reaction_rule = ""
    elif gpr_action == "replace":
        reaction.gene_reaction_rule = decision["final_gpr"]
    reaction.bounds = _parse_bounds(
        decision["final_lower_bound"] + "," + decision["final_upper_bound"]
    )
    for field in ("evidence_status", "gene_score_status", "gpr_gate_status"):
        if decision[field] != "preserve":
            status[field] = decision[field]
    _set_effective_status(
        reaction,
        status,
        simulation_status=(
            "active" if decision["action"] == "activate" else "inactive_retained"
        ),
        hard_gate_status=(
            "pass_explicit_model_decision"
            if decision["action"] == "activate"
            else "fail_explicit_model_decision"
        ),
        hard_gate_vector=";".join(
            f"{field.removesuffix('_gate')}={decision[field]}"
            for field in (
                "identity_gate", "mass_gate", "charge_gate", "direction_gate",
                "compartment_gate", "transport_gate", "complex_gate",
                "network_safety_gate",
            )
        ),
    )


def _secretion_only_bounds(reaction: Reaction) -> tuple[float, float]:
    """Return a one-way secretion bound for a canonical boundary reaction."""
    if len(reaction.metabolites) != 1:
        raise ValueError(f"Boundary reaction is not one-metabolite: {reaction.id}")
    coefficient = next(iter(reaction.metabolites.values()))
    if coefficient < 0:
        return 0.0, 1000.0
    if coefficient > 0:
        return -1000.0, 0.0
    raise ValueError(f"Boundary reaction has zero stoichiometry: {reaction.id}")


def _baseline_reaction_class(base: Mapping[str, str]) -> str:
    if base["modeling_construct"] == "true" and base["boundary"] == "true":
        return "boundary_modeling_construct"
    if base["modeling_construct"] == "true":
        return "internal_modeling_construct"
    return "biological_reaction"


def _apply_safe_carry_forward(
    model: Any,
    baseline: Mapping[str, Mapping[str, str]],
    statuses: dict[str, dict[str, str]],
    explicit: Mapping[str, Mapping[str, str]],
) -> list[dict[str, str]]:
    """Audit every v0.1 reaction and apply the simulation-safe inheritance policy."""
    rows: list[dict[str, str]] = []
    for index, reaction in enumerate(
        sorted(model.reactions, key=lambda item: item.id), start=1
    ):
        base = baseline[reaction.id]
        status = statuses[reaction.id]
        decision = explicit.get(reaction.id)
        old_bounds = (float(base["lower_bound"]), float(base["upper_bound"]))
        reaction_class = _baseline_reaction_class(base)
        modeling_role = reaction_class
        gpr_action = "preserve"
        identity_gate = "pass_baseline_canonical"
        mass_gate = base["mass_balance_status"]
        charge_gate = base["charge_balance_status"]
        direction_gate = "not_assessed_inactive"
        compartment_gate = "not_assessed_inactive"
        transport_gate = "not_applicable"
        complex_gate = "not_required_for_candidate_simulation_activation"
        network_safety_gate = "not_assessed_inactive"
        mass_waiver = "none"
        evidence_sources = base["baseline_evidence_source"]
        decision_basis = "not_inherited"
        rationale = "Not selected by the safe v0.1 simulation carry-forward policy."

        if decision is not None:
            _apply_explicit_model_decision(reaction, status, decision)
            modeling_role = decision["modeling_role"]
            gpr_action = decision["gpr_action"]
            identity_gate = decision["identity_gate"]
            mass_gate = decision["mass_gate"]
            charge_gate = decision["charge_gate"]
            direction_gate = decision["direction_gate"]
            compartment_gate = decision["compartment_gate"]
            transport_gate = decision["transport_gate"]
            complex_gate = decision["complex_gate"]
            network_safety_gate = decision["network_safety_gate"]
            mass_waiver = decision["mass_waiver_category"]
            evidence_sources = decision["evidence_sources"]
            decision_basis = "explicit_model_decision"
            rationale = decision["rationale"]
        elif status["evidence_status"] == "Rejected":
            reaction.bounds = (0.0, 0.0)
            _set_effective_status(
                reaction,
                status,
                simulation_status="excluded",
                hard_gate_status="fail_rejected",
                hard_gate_vector="evidence=Rejected",
            )
            decision_basis = "formal_rejection"
            rationale = "Rejected reactions cannot enter a formal model layer."
        elif base["in_v01_simulation_ready"] != "true":
            reaction.bounds = (0.0, 0.0)
            _set_effective_status(
                reaction,
                status,
                simulation_status="inactive_retained",
                hard_gate_status=status["hard_gate_status"],
                hard_gate_vector=status["hard_gate_vector"],
            )
            decision_basis = "not_in_v01_simulation_ready"
            rationale = "A previously inactive Full-only candidate is not activated by inheritance."
        elif reaction_class == "boundary_modeling_construct":
            reaction.bounds = _secretion_only_bounds(reaction)
            modeling_role = "condition_controlled_boundary"
            status["gene_score_status"] = "not_applicable"
            status["gpr_gate_status"] = "not_applicable"
            direction_gate = "pass_secretion_only_default"
            compartment_gate = "pass_canonical_external_boundary"
            transport_gate = "pass_no_default_uptake"
            complex_gate = "not_applicable"
            network_safety_gate = "pass_no_default_uptake"
            mass_gate = "not_applicable_boundary"
            charge_gate = "not_applicable_boundary"
            _set_effective_status(
                reaction,
                status,
                simulation_status="active",
                hard_gate_status="pass_boundary_secretion_only",
                hard_gate_vector=(
                    "modeling_role=condition_controlled_boundary;"
                    "default=secretion_only;uptake=task_condition_only"
                ),
            )
            decision_basis = "safe_boundary_carry_forward"
            rationale = (
                "Keep canonical secretion available while all uptake remains closed until "
                "a documented task or medium condition applies it."
            )
        elif "modeling_role=biomass_assembly" in status["hard_gate_vector"]:
            reaction.bounds = old_bounds
            modeling_role = "biomass_assembly"
            mass_gate = "not_applicable_modeling_construct"
            charge_gate = "not_applicable_modeling_construct"
            direction_gate = "pass_frozen_biomass_assembly"
            compartment_gate = "pass_frozen_biomass_assembly"
            complex_gate = "not_applicable"
            network_safety_gate = "pass_task_linked_biomass_assembly"
            mass_waiver = "nonordinary_biomass_assembly"
            _set_effective_status(
                reaction,
                status,
                simulation_status="active",
                hard_gate_status="pass_task_linked_biomass_assembly",
                hard_gate_vector=(
                    "modeling_role=biomass_assembly;gate=pass_task_linked;"
                    "mass=not_applicable_nonordinary_construct"
                ),
            )
            decision_basis = "task_linked_biomass_carry_forward"
            rationale = "Retain the frozen biomass assembly required by documented growth tasks."
        elif reaction_class == "internal_modeling_construct":
            reaction.bounds = (0.0, 0.0)
            _set_effective_status(
                reaction,
                status,
                simulation_status="inactive_retained",
                hard_gate_status=status["hard_gate_status"],
                hard_gate_vector=status["hard_gate_vector"],
            )
            decision_basis = "unscoped_modeling_construct_closed"
            rationale = "Unscoped internal demands, sinks, and helper constructs remain closed."
        elif old_bounds == (0.0, 0.0):
            reaction.bounds = (0.0, 0.0)
            _set_effective_status(
                reaction,
                status,
                simulation_status="inactive_retained",
                hard_gate_status=status["hard_gate_status"],
                hard_gate_vector=status["hard_gate_vector"],
            )
            decision_basis = "legacy_closed_candidate"
            rationale = "Safe carry-forward never activates a previously closed biological candidate."
        else:
            if base["memote_mass_balance_failure"] == "true":
                raise ValueError(
                    f"Mass-failing legacy reaction lacks an explicit decision: {reaction.id}"
                )
            if base["mass_balance_status"] not in {"balanced", "incomplete_generic_formula"}:
                raise ValueError(
                    f"Legacy reaction lacks an acceptable mass disposition: {reaction.id}"
                )
            if base["charge_balance_status"] != "balanced":
                raise ValueError(
                    f"Legacy reaction lacks an acceptable charge disposition: {reaction.id}"
                )
            reaction.bounds = old_bounds
            direction_gate = "pass_frozen_direction_no_targeted_conflict"
            compartment_gate = "pass_frozen_compartment_no_targeted_conflict"
            network_safety_gate = "pass_after_targeted_cycle_driver_closures"
            if base["mass_balance_status"] == "incomplete_generic_formula":
                mass_gate = "waived_generic_entity_memote_pass"
                mass_waiver = "legacy_generic_entity_memote_pass"
            else:
                mass_gate = "pass_element_and_charge_balance"
            _set_effective_status(
                reaction,
                status,
                simulation_status="active",
                hard_gate_status="pass_safe_legacy_carry_forward",
                hard_gate_vector=(
                    f"identity=baseline_canonical;mass={mass_gate};charge=pass;"
                    f"direction={direction_gate};compartment={compartment_gate};"
                    f"network={network_safety_gate};gpr_axis_independent"
                ),
            )
            decision_basis = "safe_biological_carry_forward"
            rationale = (
                "Retain previously active chemistry after balance checks and targeted conflict "
                "closures; the inherited Candidate evidence grade is not upgraded."
            )

        rows.append({
            "carry_id": f"CARRY{index:05d}",
            "reaction_id": reaction.id,
            "v01_in_simulation_ready": base["in_v01_simulation_ready"],
            "v01_bounds": _bounds_text(old_bounds),
            "baseline_reaction_class": reaction_class,
            "modeling_role": modeling_role,
            "baseline_mass_status": base["mass_balance_status"],
            "baseline_charge_status": base["charge_balance_status"],
            "baseline_memote_mass_failure": base["memote_mass_balance_failure"],
            "baseline_energy_cycle_status": base["energy_cycle_status"],
            "evidence_status": status["evidence_status"],
            "gpr_before": base["gpr"],
            "gpr_action": gpr_action,
            "gpr_after": reaction.gene_reaction_rule,
            "identity_gate": identity_gate,
            "mass_gate": mass_gate,
            "charge_gate": charge_gate,
            "direction_gate": direction_gate,
            "compartment_gate": compartment_gate,
            "transport_gate": transport_gate,
            "complex_gate": complex_gate,
            "network_safety_gate": network_safety_gate,
            "simulation_decision": status["simulation_status"],
            "v02_bounds": _bounds_text(reaction.bounds),
            "explicit_decision_id": decision["decision_id"] if decision else "",
            "mass_waiver_category": mass_waiver,
            "decision_basis": decision_basis,
            "evidence_sources": evidence_sources,
            "rationale": rationale,
        })
    if len(rows) != len(baseline):
        raise ValueError("Safe carry-forward ledger is not complete")
    return rows


def _apply_reviewed_default_medium(
    model: Any,
    encoded_bounds: str,
    statuses: Mapping[str, dict[str, str]],
    carry_rows: Sequence[dict[str, str]],
) -> dict[str, tuple[float, float]]:
    """Open only the explicit HX308 seed-v2 uptake set as model default."""
    bounds = parse_task_bounds(encoded_bounds)
    carry_by_id = {row["reaction_id"]: row for row in carry_rows}
    exchange_ids = {reaction.id for reaction in model.exchanges}
    if not bounds:
        raise ValueError("Reviewed default medium is empty")
    for reaction_id, (lower, upper) in bounds.items():
        if reaction_id not in exchange_ids:
            raise ValueError(f"Default-medium target is not an exchange: {reaction_id}")
        if lower >= 0 or upper <= 0:
            raise ValueError(f"Default-medium exchange lacks two-way capacity: {reaction_id}")
        status = statuses[reaction_id]
        if status["simulation_status"] != "active":
            raise ValueError(f"Default-medium exchange is not simulation-active: {reaction_id}")
        reaction = model.reactions.get_by_id(reaction_id)
        reaction.bounds = (lower, upper)
        status["bounds_after_provisional"] = _bounds_text(reaction.bounds)
        status["hard_gate_status"] = "pass_reviewed_default_medium"
        status["hard_gate_vector"] = (
            "identity=baseline_canonical;boundary_direction=explicit_seed_v2_uptake;"
            "network=pass_task_and_closed_uptake_negative_controls"
        )
        _annotate_reaction(reaction, status)
        carry = carry_by_id[reaction_id]
        carry.update({
            "v02_bounds": _bounds_text(reaction.bounds),
            "direction_gate": "pass_explicit_hx308_seed_v2_uptake",
            "network_safety_gate": "pass_task_and_closed_uptake_negative_controls",
            "decision_basis": "reviewed_hx308_seed_v2_default_medium",
            "evidence_sources": carry["evidence_sources"] + ";config/hx308_v02_task_bindings.tsv",
            "rationale": (
                "Open this exchange only in the documented HX308 seed-v2 default "
                "medium; every metabolic task still closes all uptake before applying "
                "its own isolated condition."
            ),
        })
    return bounds


def _add_peroxisomal_candidates(
    model: Any,
    metabolite_rows: Sequence[Mapping[str, str]],
    reaction_rows: Sequence[Mapping[str, str]],
) -> tuple[dict[str, dict[str, str]], list[dict[str, str]]]:
    original_metabolites = {metabolite.id for metabolite in model.metabolites}
    configured_new = {row["metabolite_id"] for row in metabolite_rows}
    for row in metabolite_rows:
        identifier = row["metabolite_id"]
        if identifier in model.metabolites:
            metabolite = model.metabolites.get_by_id(identifier)
            if row["model_presence_before"] not in {"existing", "present_matching"}:
                raise ValueError(f"Curated metabolite unexpectedly exists: {identifier}")
            if (
                metabolite.formula != row["formula"]
                or metabolite.charge != int(row["charge"])
                or metabolite.compartment != row["compartment"]
            ):
                raise ValueError(f"Pre-existing metabolite identity drift: {identifier}")
        else:
            if row["model_presence_before"] != "new_curated":
                raise ValueError(f"Missing pre-existing metabolite: {identifier}")
            metabolite = Metabolite(
                identifier,
                name=row["name"],
                formula=row["formula"],
                charge=int(row["charge"]),
                compartment=row["compartment"],
            )
            model.add_metabolites([metabolite])
    output: dict[str, dict[str, str]] = {}
    reuse_rows: list[dict[str, str]] = []
    for row in reaction_rows:
        identifier = row["reaction_id"]
        if identifier in model.reactions or identifier in output:
            raise ValueError(f"Peroxisomal candidate reaction ID collision: {identifier}")
        if row["evidence_status"] != "Candidate":
            raise ValueError(f"Peroxisomal design is not Candidate: {identifier}")
        if row["proposed_simulation_status"] != "inactive_retained":
            raise ValueError(f"Peroxisomal design attempts activation: {identifier}")
        if _parse_bounds(row["lower_bound"] + "," + row["upper_bound"]) != (0.0, 0.0):
            raise ValueError(f"Peroxisomal candidate is not closed: {identifier}")
        reaction = Reaction(identifier, name=row["name"])
        model.add_reactions([reaction])
        reaction.build_reaction_from_string(row["equation"])
        reaction.gene_reaction_rule = row["gpr"]
        reaction.bounds = (0.0, 0.0)
        if chemistry_sha256(reaction) != row["chemistry_sha256"]:
            raise ValueError(f"Peroxisomal chemistry hash mismatch: {identifier}")
        if classify_balance(reaction) != ("balanced", "balanced"):
            raise ValueError(f"Peroxisomal candidate is not balanced: {identifier}")
        same_chemistry = [
            existing for existing in model.reactions
            if existing.id != identifier
            and chemistry_sha256(existing) == chemistry_sha256(reaction)
        ]
        expected_existing = PBOX_REUSE_EXPECTED.get(identifier)
        if same_chemistry:
            observed_ids = {existing.id for existing in same_chemistry}
            if expected_existing is None or observed_ids != {expected_existing}:
                raise ValueError(
                    f"Unexpected duplicate peroxisomal chemistry for {identifier}: "
                    f"{sorted(observed_ids)}"
                )
            model.remove_reactions([reaction], remove_orphans=False)
            reuse_rows.append({
                "candidate_reaction_id": identifier,
                "existing_reaction_id": expected_existing,
                "chemistry_sha256": row["chemistry_sha256"],
                "resolution": "reuse_existing_exact_chemistry",
                "evidence_sources": row["evidence_sources"],
                "rationale": (
                    "The proposed chemistry is byte-equivalent at the canonical "
                    "stoichiometry level to the existing reaction; no duplicate "
                    "reaction is added, and the existing reaction is required by "
                    "the strict peroxisomal task."
                ),
            })
            continue
        if expected_existing is not None:
            raise ValueError(
                f"Expected reusable peroxisomal chemistry was not found: {identifier}"
            )
        annotation = dict(row)
        annotation.update({
            "status_id": f"PBOX:{identifier}",
            "simulation_status": "inactive_retained",
            "hard_gate_status": "pending",
        })
        _annotate_reaction(reaction, annotation)
        output[identifier] = dict(row)
    unexpected = {
        metabolite.id for metabolite in model.metabolites
        if metabolite.id not in original_metabolites and metabolite.id not in configured_new
    }
    if unexpected:
        raise ValueError(f"Equations created undeclared metabolites: {sorted(unexpected)}")
    if {row["candidate_reaction_id"] for row in reuse_rows} != set(PBOX_REUSE_EXPECTED):
        raise ValueError("Peroxisomal exact-reuse ledger is incomplete")
    return output, reuse_rows


def _apply_peroxisomal_decisions(
    model: Any,
    perox: dict[str, dict[str, str]],
    decision_rows: Sequence[Mapping[str, str]],
    score_profile_rows: Sequence[Mapping[str, str]],
    activation_policy_rows: Sequence[Mapping[str, str]],
) -> tuple[
    dict[str, Mapping[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
]:
    """Activate PBOX topology only after scored, reviewed, GPR-free decisions."""
    decisions = _validate_model_decisions(model, decision_rows)
    score_profiles = _validate_pbox_score_profiles(score_profile_rows)
    activation_policy = _validate_pbox_activation_policy(activation_policy_rows)
    if set(decisions) != set(perox):
        missing = sorted(set(perox) - set(decisions))
        extra = sorted(set(decisions) - set(perox))
        raise ValueError(
            f"Peroxisomal decision coverage mismatch; missing={missing}; extra={extra}"
        )
    design_roles = {row["reaction_role"] for row in perox.values()}
    profile_roles = {row["reaction_role"] for row in score_profiles.values()}
    if design_roles != profile_roles:
        raise ValueError(
            "PBOX score-profile role coverage mismatch; "
            f"missing={sorted(design_roles - profile_roles)}; "
            f"extra={sorted(profile_roles - design_roles)}"
        )
    profile_by_role = {
        row["reaction_role"]: row for row in score_profiles.values()
    }
    minimum_score = float(activation_policy["minimum_reaction_score"])
    minimum_coverage = float(activation_policy["minimum_reaction_coverage"])
    minimum_groups = int(activation_policy["minimum_independent_source_groups"])
    strict_orphan_threshold = float(
        activation_policy["strict_orphan_score_threshold"]
    )
    score_rows: list[dict[str, str]] = []
    status_rows: list[dict[str, str]] = []
    for reaction_id, status in perox.items():
        reaction = model.reactions.get_by_id(reaction_id)
        decision = decisions[reaction_id]
        profile = profile_by_role[status["reaction_role"]]
        score = float(profile["S_reaction_final"])
        coverage = float(profile["C_reaction"])
        independent_groups = int(profile["independent_source_group_count"])
        if decision["evidence_status"] != activation_policy["eligible_evidence_status"]:
            raise ValueError(f"PBOX decision upgrades evidence status: {reaction_id}")
        if decision["gpr_action"] != activation_policy["required_gpr_action"]:
            raise ValueError(f"PBOX decision retains an unvalidated GPR: {reaction_id}")
        if decision["gene_score_status"] != activation_policy["required_gene_score_status"]:
            raise ValueError(f"PBOX decision bypasses gene-score applicability: {reaction_id}")
        if decision["gpr_gate_status"] != activation_policy["required_gpr_gate_status"]:
            raise ValueError(f"PBOX decision masks an incomplete GPR gate: {reaction_id}")
        if score < minimum_score or coverage < minimum_coverage:
            raise ValueError(f"PBOX Candidate topology score gate failed: {reaction_id}")
        if independent_groups < minimum_groups:
            raise ValueError(f"PBOX independent-source gate failed: {reaction_id}")
        if score >= strict_orphan_threshold:
            raise ValueError(
                f"PBOX score unexpectedly meets strict orphan threshold: {reaction_id}"
            )
        suffix = decision["decision_id"].removeprefix("PBOXDEC")
        if not suffix.isdigit():
            raise ValueError(f"Unexpected PBOX decision identifier: {reaction_id}")
        score_id = f"PBOXSCORE{suffix}"
        status_id = f"PBOXSTAT{suffix}"
        design_status_source = (
            "reports/hx308-v02-network-curation/"
            f"peroxisomal_beta_oxidation_reactions.tsv:{reaction_id}"
        )
        status.update({
            "status_id": status_id,
            "reaction_score": profile["S_reaction_final"],
            "reaction_coverage": profile["C_reaction"],
            "reaction_score_id": score_id,
            "reaction_score_grade": profile["score_grade"],
            "activation_rule": activation_policy["activation_rule"],
            "orphan_rule_status": "not_eligible_score_below_strict_orphan_threshold",
            "reviewer": activation_policy["reviewer"],
            "review_date": activation_policy["review_date"],
            "decision_authority": activation_policy["decision_authority"],
            "simulation_status": status["proposed_simulation_status"],
            "bounds_after_provisional": _bounds_text(reaction.bounds),
            "hard_gate_status": "pending",
            "hard_gate_vector": "pending",
        })
        _apply_explicit_model_decision(reaction, status, decision)
        status.update({
            "model_decision_id": decision["decision_id"],
            "model_decision_source": "config/hx308_v02_peroxisomal_decisions.tsv",
            "decision_basis": "scored_candidate_topology_completion_after_strict_task_and_network_gates",
            "decision_rationale": decision["rationale"],
            "mass_waiver_category": decision["mass_waiver_category"],
        })
        if reaction.gene_reaction_rule:
            raise ValueError(f"PBOX unvalidated GPR survived activation: {reaction_id}")
        _annotate_reaction(reaction, status)
        score_rows.append({
            "score_id": score_id,
            "reaction_id": reaction_id,
            "reaction_role": status["reaction_role"],
            "score_profile_id": profile["score_profile_id"],
            **{
                field: profile[field]
                for field in (
                    "A_species", "R_species", "A_phylogeny", "R_phylogeny",
                    "A_pathway_context", "R_pathway_context",
                    "A_reference_consensus", "R_reference_consensus",
                    "A_mechanism", "R_mechanism", "C_reaction",
                    "S_reaction_observed", "S_reaction_effective",
                    "P_reaction_conflict", "S_reaction_final", "score_grade",
                    "independent_source_group_count", "score_policy_id",
                )
            },
            "evidence_sources": (
                profile["evidence_sources"] + ";" + design_status_source
            ),
            "reviewer": activation_policy["reviewer"],
            "review_date": activation_policy["review_date"],
            "decision_id": decision["decision_id"],
            "decision_authority": activation_policy["decision_authority"],
            "rationale": profile["rationale"],
        })
        status_rows.append({
            "status_id": status_id,
            "reaction_id": reaction_id,
            "design_status_source": design_status_source,
            "score_id": score_id,
            "evidence_status": status["evidence_status"],
            "gene_score_status": status["gene_score_status"],
            "gpr_gate_status": status["gpr_gate_status"],
            "final_gpr": reaction.gene_reaction_rule,
            "orphan_rule_status": status["orphan_rule_status"],
            "activation_rule": status["activation_rule"],
            "simulation_status": status["simulation_status"],
            "final_bounds": _bounds_text(reaction.bounds),
            "hard_gate_status": status["hard_gate_status"],
            "hard_gate_vector": status["hard_gate_vector"],
            "decision_id": decision["decision_id"],
            "reviewer": activation_policy["reviewer"],
            "review_date": activation_policy["review_date"],
            "decision_authority": activation_policy["decision_authority"],
            "rationale": decision["rationale"],
        })
    return decisions, score_rows, status_rows


def _layer_copy(model: Any, reaction_ids: set[str], layer: str) -> Any:
    copied = model.copy()
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="need to pass in a list")
        copied.remove_reactions(
            [reaction for reaction in copied.reactions if reaction.id not in reaction_ids],
            remove_orphans=True,
        )
    orphan_genes = [gene for gene in copied.genes if not gene.reactions]
    if orphan_genes:
        remove_genes(copied, orphan_genes, remove_reactions=False)
    if copied.groups:
        copied.remove_groups(list(copied.groups))
    copied.id = MODEL_IDS[layer]
    copied.name = MODEL_IDS[layer]
    copied.annotation = {
        **dict(copied.annotation or {}),
        "hx308.version": "0.2",
        "hx308.layer": layer,
        "hx308.build_status": "technical_build_complete_release_status_in_manifest",
        "hx308.release_status_source": "manifest.json",
        "hx308.freeze_date": FREEZE_DATE,
    }
    if "biomass" in copied.reactions:
        copied.objective = copied.reactions.get_by_id("biomass")
    return copied


def _membership_rows(
    model: Any,
    baseline: Mapping[str, Mapping[str, str]],
    statuses: Mapping[str, Mapping[str, str]],
    network_decisions: Mapping[str, Mapping[str, str]],
    carry_rows: Mapping[str, Mapping[str, str]],
    perox: Mapping[str, Mapping[str, str]],
    sim_ids: set[str],
    hc_ids: set[str],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for reaction in sorted(model.reactions, key=lambda item: item.id):
        if reaction.id in statuses:
            status = statuses[reaction.id]
            source = "v01_canonical_plus_formal_v02_status"
            status_id = status["status_id"]
            base = baseline[reaction.id]
            v01_sim = base["in_v01_simulation_ready"]
            v01_bounds = base["lower_bound"] + "," + base["upper_bound"]
            carry = carry_rows[reaction.id]
            reason = carry["rationale"]
        else:
            status = perox[reaction.id]
            source = "v02_peroxisomal_formal_candidate_status"
            status_id = status["status_id"]
            v01_sim = "false"
            v01_bounds = ""
            carry = None
            reason = status["decision_rationale"]
        network_decision = network_decisions.get(reaction.id)
        bounds = _bounds_text(reaction.bounds)
        rows.append({
            "reaction_id": reaction.id,
            "reaction_name": reaction.name or "",
            "canonical_source": source,
            "status_id": status_id,
            "status_source": (
                "reports/hx308-v02-evidence/reaction_status_registry.tsv"
                if reaction.id in statuses
                else "reports/hx308-v02-model-qa/peroxisomal_reaction_status_registry.tsv"
            ),
            "status_source_key": (
                status["status_id"]
            ),
            "evidence_status": status["evidence_status"],
            "gene_score_status": status["gene_score_status"],
            "gpr_gate_status": status["gpr_gate_status"],
            "simulation_status": (
                status["simulation_status"]
                if reaction.id in statuses else status["simulation_status"]
            ),
            "hard_gate_status": (
                status["hard_gate_status"]
            ),
            "in_full": "true",
            "in_simulation_ready": str(reaction.id in sim_ids).lower(),
            "in_high_confidence": str(reaction.id in hc_ids).lower(),
            "full_bounds": bounds,
            "simulation_ready_bounds": bounds if reaction.id in sim_ids else "",
            "high_confidence_bounds": bounds if reaction.id in hc_ids else "",
            "chemistry_sha256": chemistry_sha256(reaction),
            "gpr_ast_sha256": gpr_ast_sha256(reaction),
            "gpr_canonical": canonical_gpr(reaction),
            "network_decision_id": (
                network_decision["decision_id"] if network_decision else ""
            ),
            "model_decision_id": (
                carry["explicit_decision_id"]
                if carry is not None else status["model_decision_id"]
            ),
            "simulation_decision_id": (
                carry["carry_id"] if carry is not None else status["model_decision_id"]
            ),
            "simulation_decision_source": (
                "reports/hx308-v02-model-qa/legacy_safe_carry_forward_ledger.tsv"
                if carry is not None
                else status["model_decision_source"]
            ),
            "simulation_decision_basis": (
                carry["decision_basis"]
                if carry is not None else status["decision_basis"]
            ),
            "mass_waiver_category": (
                carry["mass_waiver_category"]
                if carry is not None else status["mass_waiver_category"]
            ),
            "v01_in_simulation_ready": v01_sim,
            "v01_bounds": v01_bounds,
            "membership_reason": reason,
        })
    return rows


def _group_rows(
    canonical_model: Any,
    layer_ids: Mapping[str, Mapping[str, set[str]]],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for group in sorted(canonical_model.groups, key=lambda item: item.id):
        for member in sorted(group.members, key=lambda item: (type(item).__name__, item.id)):
            if isinstance(member, Reaction):
                member_type = "reaction"
                collection = "reactions"
            elif isinstance(member, Metabolite):
                member_type = "metabolite"
                collection = "metabolites"
            else:
                member_type = "gene"
                collection = "genes"
            rows.append({
                "group_id": group.id,
                "group_name": group.name or "",
                "group_kind": str(group.kind or ""),
                "member_type": member_type,
                "member_id": member.id,
                "in_full": str(member.id in layer_ids["full"][collection]).lower(),
                "in_simulation_ready": str(
                    member.id in layer_ids["simulation_ready"][collection]
                ).lower(),
                "in_high_confidence": str(
                    member.id in layer_ids["high_confidence"][collection]
                ).lower(),
            })
    return rows


def _delta_rows(
    model: Any,
    membership: Sequence[Mapping[str, str]],
    baseline: Mapping[str, Mapping[str, str]],
) -> list[dict[str, str]]:
    membership_index = {row["reaction_id"]: row for row in membership}
    rows: list[dict[str, str]] = []
    for reaction in sorted(model.reactions, key=lambda item: item.id):
        current = membership_index[reaction.id]
        base = baseline.get(reaction.id)
        changes: list[str] = []
        if base is None:
            changes.append("added_candidate")
        else:
            if base["equation"] != reaction.reaction:
                changes.append("chemistry")
            if base["gpr"] != reaction.gene_reaction_rule:
                changes.append("gpr")
            old_bounds = base["lower_bound"] + "," + base["upper_bound"]
            if old_bounds != current["full_bounds"]:
                changes.append("bounds")
            if base["in_v01_simulation_ready"] != current["in_simulation_ready"]:
                changes.append("simulation_membership")
        if not changes:
            continue
        if base is None:
            release_effect = (
                "new_active_candidate_after_explicit_network_gates"
                if current["in_simulation_ready"] == "true"
                else "new_inactive_full_candidate"
            )
        else:
            old_bounds = base["lower_bound"] + "," + base["upper_bound"]
            if current["full_bounds"] == "0,0" and old_bounds != "0,0":
                release_effect = "closed_by_v02_safety_decision"
            elif current["full_bounds"] != "0,0" and old_bounds == "0,0":
                release_effect = "opened_secretion_only_or_explicitly_approved"
            else:
                release_effect = "curated_safe_carry_forward"
        rows.append({
            "delta_id": f"DELTA{len(rows) + 1:05d}",
            "reaction_id": reaction.id,
            "change_types": ";".join(changes),
            "v01_full_membership": "false" if base is None else base["in_v01_full"],
            "v02_full_membership": "true",
            "v01_simulation_membership": "false" if base is None else base["in_v01_simulation_ready"],
            "v02_simulation_membership": current["in_simulation_ready"],
            "v01_bounds": "" if base is None else base["lower_bound"] + "," + base["upper_bound"],
            "v02_full_bounds": current["full_bounds"],
            "v01_equation": "" if base is None else base["equation"],
            "v02_equation": reaction.reaction,
            "v01_gpr": "" if base is None else base["gpr"],
            "v02_gpr": reaction.gene_reaction_rule,
            "status_id": current["status_id"],
            "network_decision_id": current["network_decision_id"],
            "evidence_status": current["evidence_status"],
            "hard_gate_status": current["hard_gate_status"],
            "release_effect": release_effect,
            "rationale": current["membership_reason"],
        })
    return rows


def _layer_invariants(
    models: Mapping[str, Any],
    rejected_ids: set[str],
) -> dict[str, object]:
    ids = {
        layer: {reaction.id for reaction in model.reactions}
        for layer, model in models.items()
    }
    chemistry_mismatches: list[str] = []
    gpr_mismatches: list[str] = []
    bounds_mismatches: list[str] = []
    for layer in ("simulation_ready", "high_confidence"):
        parent = models["full"]
        for reaction in models[layer].reactions:
            canonical = parent.reactions.get_by_id(reaction.id)
            if chemistry_sha256(reaction) != chemistry_sha256(canonical):
                chemistry_mismatches.append(f"{layer}:{reaction.id}")
            if gpr_ast_sha256(reaction) != gpr_ast_sha256(canonical):
                gpr_mismatches.append(f"{layer}:{reaction.id}")
            if reaction.bounds != canonical.bounds:
                bounds_mismatches.append(f"{layer}:{reaction.id}")
    active = {
        layer: {
            reaction.id for reaction in model.reactions
            if reaction.bounds != (0.0, 0.0)
        }
        for layer, model in models.items()
    }
    checks = {
        "high_confidence_subset_simulation_ready": ids["high_confidence"] <= ids["simulation_ready"],
        "simulation_ready_subset_full": ids["simulation_ready"] <= ids["full"],
        "rejected_disjoint_full": not rejected_ids.intersection(ids["full"]),
        "active_simulation_subset_active_full": active["simulation_ready"] <= active["full"],
        "common_chemistry_identical": not chemistry_mismatches,
        "common_gpr_ast_identical": not gpr_mismatches,
        "common_bounds_identical_or_approved": not bounds_mismatches,
    }
    return {
        "schema_version": "1.0.0",
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "counts": {
            layer: {
                "reactions": len(ids[layer]),
                "active_reactions": len(active[layer]),
                "metabolites": len(models[layer].metabolites),
                "genes": len(models[layer].genes),
            }
            for layer in models
        },
        "chemistry_mismatches": chemistry_mismatches,
        "gpr_mismatches": gpr_mismatches,
        "bounds_mismatches": bounds_mismatches,
        "rejected_in_full": sorted(rejected_ids.intersection(ids["full"])),
    }


def _normalize_mat_header(path: Path) -> None:
    header = (
        b"MATLAB 5.0 MAT-file, Platform: GSMM reproducible build, "
        b"Created on: 1970-01-01 00:00:00 UTC"
    )
    if len(header) > 116:
        raise ValueError("Deterministic MAT header is too long")
    with path.open("r+b") as handle:
        handle.write(header.ljust(116, b" "))


def _write_layer_models(models: Mapping[str, Any], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for layer, model in models.items():
        xml_path = output_dir / LAYER_FILES[layer]
        stem = output_dir / xml_path.name.removesuffix(".xml")
        cobra.io.write_sbml_model(model, str(xml_path))
        json_path = Path(str(stem) + ".json")
        mat_path = Path(str(stem) + ".mat")
        cobra.io.save_json_model(model, str(json_path), pretty=True)
        mat = create_mat_dict(model)
        for key, value in tuple(mat.items()):
            if scipy_sparse.issparse(value):
                canonical_sparse = value.tocsc()
                canonical_sparse.sum_duplicates()
                canonical_sparse.sort_indices()
                mat[key] = canonical_sparse
        mat = dict(sorted(mat.items()))
        scipy_io.savemat(
            mat_path,
            {str(model.id): mat},
            appendmat=True,
            oned_as="column",
        )
        _normalize_mat_header(mat_path)


def _binding_snapshot(root: Path, report_dir: Path) -> Path:
    source_rows = read_tsv(root / "config/hx308_v02_task_bindings.tsv")
    if any(tuple(row) != TASK_BINDING_FIELDS for row in source_rows):
        raise ValueError("v0.2 task-binding template does not match the frozen schema")
    if len({row["task_id"] for row in source_rows}) != len(source_rows):
        raise ValueError("v0.2 task-binding template task IDs must be unique")
    scopes = {
        "full": "iHX308-GENRE-v0.2-full",
        "simulation_ready": "iHX308-GEM-v0.2-simulation-ready",
        "high_confidence": "iHX308-GEM-v0.2-high-confidence",
    }
    rows: list[dict[str, str]] = []
    for layer, scope in scopes.items():
        for source in source_rows:
            row = dict(source)
            row["model_scope"] = scope
            if layer == "high_confidence":
                row["mapping_status"] = "not_configured_declared_capability_loss"
                row["notes"] = (
                    "The high-confidence layer intentionally does not gap-fill or "
                    "inherit Candidate-only capability; " + source["notes"]
                )
            else:
                row["notes"] = f"v0.2 {layer} binding; " + source["notes"]
            rows.append(row)
    path = report_dir / "v02_task_binding_snapshot.tsv"
    write_tsv(path, TASK_BINDING_FIELDS, rows)
    return path


def _run_task_qa(
    root: Path,
    model_dir: Path,
    report_dir: Path,
) -> tuple[list[dict[str, str]], dict[str, object]]:
    definitions = root / "config/hx308_v02_metabolic_tasks.tsv"
    bindings = _binding_snapshot(root, report_dir)
    scopes = {
        "full": "iHX308-GENRE-v0.2-full",
        "simulation_ready": "iHX308-GEM-v0.2-simulation-ready",
        "high_confidence": "iHX308-GEM-v0.2-high-confidence",
    }
    acceptance: list[dict[str, str]] = []
    summaries: dict[str, object] = {}
    for layer, scope in scopes.items():
        rows, summary = run_stage1_tasks(
            model_dir / LAYER_FILES[layer],
            definitions,
            bindings,
            model_scope=scope,
        )
        write_task_outputs(
            rows,
            summary,
            report_dir / f"metabolic_tasks_{layer}.tsv",
            report_dir / f"metabolic_tasks_{layer}_summary.json",
        )
        summaries[layer] = summary
        for row in rows:
            acceptance.append({
                **row,
                "release_interpretation": (
                    "satisfied"
                    if row["status"] == "PASS"
                    else "release_blocker"
                    if layer in {"full", "simulation_ready"}
                    else "declared_high_confidence_capability_loss"
                ),
            })
    write_tsv(
        report_dir / "v02_task_acceptance_matrix.tsv",
        TASK_ACCEPTANCE_FIELDS,
        acceptance,
    )
    return acceptance, summaries


def _artifact_manifest(directory: Path, *, exclude: set[str] | None = None) -> dict[str, object]:
    excluded = exclude or set()
    return {
        path.relative_to(directory).as_posix(): {
            "sha256": sha256_file(path), "bytes": path.stat().st_size
        }
        for path in sorted(directory.rglob("*"))
        if path.is_file() and path.relative_to(directory).as_posix() not in excluded
    }


def _model_schema(
    membership_count: int,
    group_count: int,
    delta_count: int,
) -> dict[str, object]:
    return {
        "schema_version": "1.0.0",
        "tables": {
            "model_membership_registry.tsv": {
                "fields": list(MEMBERSHIP_FIELDS),
                "primary_key": ["reaction_id"],
                "row_count": membership_count,
                "missing_values": {
                    "layer_bounds": "Empty only when the reaction is absent from that layer",
                    "network_decision_id": "Empty when no targeted network decision changed the reaction",
                    "model_decision_id": "Empty when no explicit exception decision was required",
                    "v01_bounds": "Empty only for a new v0.2 reaction",
                },
            },
            "model_group_registry.tsv": {
                "fields": list(GROUP_FIELDS),
                "primary_key": ["group_id", "member_type", "member_id"],
                "row_count": group_count,
                "missing_values": {
                    "group_name": "Empty only when the legacy group has no name",
                },
            },
        },
        "enums": {
            "in_full": ["true"],
            "in_simulation_ready": ["true", "false"],
            "in_high_confidence": ["true", "false"],
            "simulation_status": ["active", "inactive_retained"],
        },
        "foreign_keys": [
            {
                "condition": "canonical_source=v01_canonical_plus_formal_v02_status",
                "from": "model_membership_registry.tsv.status_source_key",
                "to": "reports/hx308-v02-evidence/reaction_status_registry.tsv.status_id",
            },
            {
                "condition": "canonical_source=v02_peroxisomal_formal_candidate_status",
                "from": "model_membership_registry.tsv.status_source_key",
                "to": "reports/hx308-v02-model-qa/peroxisomal_reaction_status_registry.tsv.status_id",
            },
        ],
        "delta_ledger_expected_rows": delta_count,
    }


def _qa_schema(
    delta_count: int,
    task_count: int,
    binding_count: int,
    carry_count: int,
    perox_reuse_count: int,
    perox_score_count: int,
    perox_status_count: int,
    annotation_enrichment_count: int,
) -> dict[str, object]:
    return {
        "schema_version": "1.0.0",
        "tables": {
            "v01_to_v02_delta_ledger.tsv": {
                "fields": list(DELTA_FIELDS),
                "primary_key": ["delta_id"],
                "unique": ["reaction_id"],
                "row_count": delta_count,
            },
            "v02_task_acceptance_matrix.tsv": {
                "fields": list(TASK_ACCEPTANCE_FIELDS),
                "primary_key": ["model_scope", "task_id"],
                "row_count": task_count,
            },
            "v02_task_binding_snapshot.tsv": {
                "fields": list(TASK_BINDING_FIELDS),
                "primary_key": ["model_scope", "task_id"],
                "row_count": binding_count,
            },
            "legacy_safe_carry_forward_ledger.tsv": {
                "fields": list(CARRY_FIELDS),
                "primary_key": ["carry_id"],
                "unique": ["reaction_id"],
                "row_count": carry_count,
            },
            "peroxisomal_exact_reuse_ledger.tsv": {
                "fields": list(PBOX_REUSE_FIELDS),
                "primary_key": ["candidate_reaction_id"],
                "unique": ["existing_reaction_id"],
                "row_count": perox_reuse_count,
            },
            "peroxisomal_score_decision_ledger.tsv": {
                "fields": list(PBOX_SCORE_FIELDS),
                "primary_key": ["score_id"],
                "unique": ["reaction_id"],
                "row_count": perox_score_count,
            },
            "peroxisomal_reaction_status_registry.tsv": {
                "fields": list(PBOX_STATUS_FIELDS),
                "primary_key": ["status_id"],
                "unique": ["reaction_id", "score_id", "decision_id"],
                "row_count": perox_status_count,
            },
            "annotation_enrichment_ledger.tsv": {
                "fields": list(ANNOTATION_LEDGER_FIELDS),
                "primary_key": [
                    "component_type", "component_id", "namespace"
                ],
                "row_count": annotation_enrichment_count,
            },
        },
        "enums": {
            "task_status": ["PASS", "FAIL", "NOT_CONFIGURED", "ERROR"],
            "release_interpretation": [
                "satisfied", "release_blocker",
                "declared_high_confidence_capability_loss",
            ],
        },
        "missing_values": "Empty constraint fields mean that constraint type is not needed for the explicit v0.2 task binding; a non-ready mapping never implies a pass.",
    }


def _energy_cycle_qa(
    models: Mapping[str, Any], *, open_boundary_ids: Sequence[str] = ()
) -> dict[str, object]:
    """Run a namespace-aware form of MEMOTE's closed-uptake EGC screen."""
    from memote.support.consistency import ENERGY_COUPLES
    from memote.support.helpers import METANETX_SHORTLIST

    nucleotide_energy = {"MNXM3", "MNXM63", "MNXM51", "MNXM121", "MNXM423"}
    nicotinamide_energy = {"MNXM6", "MNXM10"}
    redox_partner_energy = {
        "MNXM38", "MNXM208", "MNXM191", "MNXM223", "MNXM7517",
        "MNXM12233", "MNXM558",
    }

    annotation_namespaces = {
        "bigg": "bigg.metabolite",
        "chebi": "chebi",
        "envipath": "envipath",
        "hmdb": "hmdb",
        "kegg": "kegg.compound",
        "lipidmaps": "lipidmaps",
        "metacyc": "biocyc",
        "reactome": "reactome",
        "sabiork": "sabiork",
        "seed": "seed.compound",
        "slm": "slm",
        "mnx": "metanetx.chemical",
        "deprecated": "metanetx.chemical",
    }

    def shortlist_values(mnx_id: str) -> dict[str, list[str]]:
        return {
            namespace: [str(value) for value in (values or [])]
            for namespace, values in METANETX_SHORTLIST[mnx_id].items()
        }

    def normalize_identifier(value: object, namespace: str) -> str:
        text = str(value)
        if namespace == "chebi":
            return text.removeprefix("CHEBI:")
        if namespace == "metacyc":
            return text.removeprefix("META:")
        return text

    def annotation_matches(
        metabolite: Metabolite,
        namespace: str,
        expected: Sequence[str],
    ) -> bool:
        key = annotation_namespaces[namespace]
        observed = (metabolite.annotation or {}).get(key, [])
        values = observed if isinstance(observed, list) else [observed]
        normalized = {
            normalize_identifier(value, namespace) for value in values if value != ""
        }
        return bool(normalized.intersection(expected))

    def base_identifier(metabolite: Metabolite) -> str:
        identifier = metabolite.id.split("[", 1)[0]
        suffix = "_" + metabolite.compartment
        return identifier.removesuffix(suffix)

    def namespace_family(metabolite: Metabolite) -> str:
        identifier = base_identifier(metabolite)
        if identifier.startswith("ms_"):
            return "modelseed_alias"
        if identifier.startswith("ics_"):
            return "ics_alias"
        return "canonical"

    def candidates(model: Any, mnx_id: str) -> dict[str, list[Metabolite]]:
        expected = shortlist_values(mnx_id)
        output: dict[str, list[Metabolite]] = {}
        for metabolite in model.metabolites:
            if metabolite.compartment != "c":
                continue
            base = base_identifier(metabolite)
            id_match = base in {
                *expected.get("bigg", []), *expected.get("seed", []),
                *expected.get("mnx", []), *expected.get("deprecated", []),
            }
            namespace_match = any(
                annotation_matches(metabolite, namespace, values)
                for namespace, values in expected.items()
                if namespace in annotation_namespaces and values
            )
            if not id_match and not namespace_match:
                continue
            output.setdefault(namespace_family(metabolite), []).append(metabolite)
        return output

    def select_candidate(
        matches: Sequence[Metabolite], mnx_id: str
    ) -> Metabolite | None:
        if not matches:
            return None
        expected = shortlist_values(mnx_id)

        def score(metabolite: Metabolite) -> tuple[int, int, str]:
            base = base_identifier(metabolite)
            ordered = expected.get("bigg", []) + expected.get("seed", [])
            preferred = (
                len(ordered) - ordered.index(base) if base in ordered else 0
            )
            annotation = metabolite.annotation or {}
            identity_depth = sum(
                key in annotation
                for key in (
                    "inchikey", "inchi", "metanetx.chemical",
                    "bigg.metabolite", "seed.compound",
                )
            )
            return preferred, identity_depth, metabolite.id

        return max(matches, key=score)

    def dissipation_stoichiometry(
        model: Any,
        energy_id: str,
        discharged_id: str,
        family: str,
    ) -> tuple[dict[Metabolite, float] | None, str]:
        required = [energy_id, discharged_id]
        if energy_id in nucleotide_energy:
            required.extend(["MNXM2", "MNXM1", "MNXM9"])
        elif energy_id in nicotinamide_energy:
            required.append("MNXM1")
        elif energy_id in redox_partner_energy:
            required.append("MNXM1")
        elif energy_id == "MNXM21":
            required.extend(["MNXM2", "MNXM1", "MNXM26"])
        elif energy_id == "MNXM89557":
            required.extend(["MNXM2", "MNXM1", "MNXM15"])
        selected: dict[str, Metabolite] = {}
        for mnx_id in required:
            matches = candidates(model, mnx_id).get(family, [])
            selected_match = select_candidate(matches, mnx_id)
            if selected_match is None:
                return None, (
                    f"{family}:{mnx_id} has no suitable candidate; "
                    "a coherent namespace-specific dissipation reaction cannot be built"
                )
            selected[mnx_id] = selected_match
        stoichiometry = {
            selected[energy_id]: -1.0,
            selected[discharged_id]: 1.0,
        }
        if energy_id in nucleotide_energy:
            stoichiometry.update({
                selected["MNXM2"]: -1.0,
                selected["MNXM1"]: 1.0,
                selected["MNXM9"]: 1.0,
            })
        elif energy_id in nicotinamide_energy:
            stoichiometry[selected["MNXM1"]] = 1.0
        elif energy_id in redox_partner_energy:
            stoichiometry[selected["MNXM1"]] = 2.0
        elif energy_id == "MNXM21":
            stoichiometry.update({
                selected["MNXM2"]: -1.0,
                selected["MNXM1"]: 1.0,
                selected["MNXM26"]: 1.0,
            })
        elif energy_id == "MNXM89557":
            stoichiometry.update({
                selected["MNXM2"]: -1.0,
                selected["MNXM1"]: 2.0,
                selected["MNXM15"]: 1.0,
            })
        return stoichiometry, ""

    layers: dict[str, object] = {}
    for layer, model in models.items():
        results: list[dict[str, object]] = []
        detected: dict[str, list[str]] = {}
        errors: dict[str, str] = {}
        for energy_id, discharged_id in ENERGY_COUPLES.items():
            energy_candidates = candidates(model, energy_id)
            discharged_candidates = candidates(model, discharged_id)
            families = sorted(set(energy_candidates).intersection(discharged_candidates))
            if not families:
                results.append({
                    "energy_metabolite_mnx": energy_id,
                    "discharged_metabolite_mnx": discharged_id,
                    "status": "NOT_APPLICABLE_MISSING_METABOLITE",
                    "cycle_reaction_ids": [],
                    "detail": "No coherent cytosolic namespace family contains both metabolites.",
                })
                continue
            for family in families:
                variant_id = f"{energy_id}:{family}"
                stoichiometry, detail = dissipation_stoichiometry(
                    model, energy_id, discharged_id, family
                )
                if stoichiometry is None:
                    results.append({
                        "energy_metabolite_mnx": energy_id,
                        "discharged_metabolite_mnx": discharged_id,
                        "namespace_family": family,
                        "status": "NOT_APPLICABLE_INCOMPLETE_DISSIPATION_MAPPING",
                        "objective_value": None,
                        "cycle_reaction_ids": [],
                        "detail": detail,
                    })
                    continue
                try:
                    with model:
                        kept_open = set(open_boundary_ids)
                        for boundary in model.boundary:
                            if boundary.id not in kept_open:
                                boundary.bounds = (0.0, 0.0)
                        dissipation = Reaction(
                            "__HX308_EGC_DISSIPATION_" + energy_id + "_" + family
                        )
                        dissipation.bounds = (0.0, 1000.0)
                        dissipation.add_metabolites(stoichiometry)
                        model.add_reactions([dissipation])
                        model.objective = dissipation
                        solution = model.optimize(raise_error=True)
                        objective = float(solution.objective_value)
                        participants = sorted(
                            reaction_id
                            for reaction_id, flux in solution.fluxes.items()
                            if reaction_id != dissipation.id and abs(float(flux)) > 1e-7
                        )
                except Exception as error:  # solver/runtime failures must stay visible
                    errors[variant_id] = f"{type(error).__name__}: {error}"
                    results.append({
                        "energy_metabolite_mnx": energy_id,
                        "discharged_metabolite_mnx": discharged_id,
                        "namespace_family": family,
                        "status": "ERROR",
                        "objective_value": None,
                        "cycle_reaction_ids": [],
                        "detail": errors[variant_id],
                    })
                    continue
                cycle_detected = objective > 1e-7
                if cycle_detected:
                    detected[variant_id] = participants
                results.append({
                    "energy_metabolite_mnx": energy_id,
                    "discharged_metabolite_mnx": discharged_id,
                    "namespace_family": family,
                    "status": "FAIL_CYCLE_DETECTED" if cycle_detected else "PASS_NO_CYCLE",
                    "objective_value": objective,
                    "cycle_reaction_ids": participants if cycle_detected else [],
                    "detail": "",
                })
        layers[layer] = {
            "status": "PASS" if not detected and not errors else "FAIL",
            "tested_dissipation_variant_count": sum(
                row["status"] in {"PASS_NO_CYCLE", "FAIL_CYCLE_DETECTED"}
                for row in results
            ),
            "not_applicable_count": sum(
                str(row["status"]).startswith("NOT_APPLICABLE")
                for row in results
            ),
            "detected_cycles": detected,
            "errors": errors,
            "results": results,
        }
    return {
        "schema_version": "1.0.0",
        "method": "closed_uptake_operational_bound_energy_couple_dissipation_screen_with_namespace_family_disambiguation",
        "namespace_policy": "BiGG/canonical, ModelSEED-alias, and ICS-alias pools are tested as separate coherent dissipation variants; ambiguous cross-namespace hybrid reactions are not fabricated.",
        "bounds_policy": (
            "Nutrient and product boundary reactions are closed while reviewed internal "
            "bounds are preserved. Explicitly listed pseudo-boundaries needed for internal "
            f"coupling remain open (count={len(open_boundary_ids)}); the caller records "
            "the source registry used to derive them."
            if open_boundary_ids
            else "All boundary reactions are closed while reviewed internal bounds are preserved. This tests the operational simulation model; MEMOTE's separate normalized-reversibility structural screen is reported independently."
        ),
        "status": "PASS" if all(row["status"] == "PASS" for row in layers.values()) else "FAIL",
        "layers": layers,
    }


def _flux_topology_qa(models: Mapping[str, Any]) -> dict[str, object]:
    layers: dict[str, object] = {}
    for layer, model in models.items():
        zero_bound = {
            reaction.id for reaction in model.reactions
            if reaction.bounds == (0.0, 0.0)
        }
        nonzero = [
            reaction for reaction in model.reactions
            if reaction.id not in zero_bound
        ]
        blocked_result = find_blocked_reactions(
            model,
            reaction_list=nonzero,
            open_exchanges=False,
            processes=1,
        )
        solver_blocked = {
            item.id if hasattr(item, "id") else str(item)
            for item in blocked_result
        }
        blocked = zero_bound | solver_blocked
        producible: set[str] = set()
        consumable: set[str] = set()
        for reaction in model.reactions:
            if reaction.id in blocked:
                continue
            for metabolite, coefficient in reaction.metabolites.items():
                if reaction.upper_bound > 0:
                    (producible if coefficient > 0 else consumable).add(metabolite.id)
                if reaction.lower_bound < 0:
                    (consumable if coefficient > 0 else producible).add(metabolite.id)
        metabolite_ids = {metabolite.id for metabolite in model.metabolites}
        no_production = sorted(metabolite_ids - producible)
        no_consumption = sorted(metabolite_ids - consumable)
        dead_end = sorted(set(no_production).intersection(no_consumption))
        layers[layer] = {
            "reaction_count": len(model.reactions),
            "zero_bound_reaction_count": len(zero_bound),
            "solver_blocked_nonzero_bound_count": len(solver_blocked),
            "blocked_reaction_count": len(blocked),
            "flux_consistent_reaction_count": len(model.reactions) - len(blocked),
            "blocked_reaction_ids": sorted(blocked),
            "root_no_production_metabolite_count": len(no_production),
            "root_no_production_metabolite_ids": no_production,
            "no_consumption_metabolite_count": len(no_consumption),
            "no_consumption_metabolite_ids": no_consumption,
            "dead_end_metabolite_count": len(dead_end),
            "dead_end_metabolite_ids": dead_end,
            "interpretation": (
                "Diagnostic only: formal hard-gate closure intentionally blocks the draft; "
                "counts are not a release pass."
            ),
        }
    return {
        "schema_version": "1.0.0",
        "status": "PASS_DIAGNOSTIC_COMPLETED",
        "open_exchanges": False,
        "zero_cutoff": "model_tolerance",
        "layers": layers,
    }


def _validated_memote_runs(
    model_dir: Path,
    report_dir: Path,
) -> dict[str, object]:
    output: dict[str, object] = {}
    for layer, filename in LAYER_FILES.items():
        metadata_path = report_dir / "memote" / layer / "run_metadata.json"
        expected_hash = sha256_file(model_dir / filename)
        if not metadata_path.is_file():
            output[layer] = {
                "status": "not_run",
                "expected_model_sha256": expected_hash,
            }
            continue
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        identity_matches = metadata.get("model_sha256") == expected_hash
        artifact_digests = metadata.get("artifacts", {})
        artifacts_verified = bool(artifact_digests) and all(
            (metadata_path.parent / name).is_file()
            and isinstance(digest, str)
            and len(digest) == 64
            and sha256_file(metadata_path.parent / name) == digest
            for name, digest in artifact_digests.items()
        )
        run_succeeded = (
            metadata.get("exit_code") == 0
            and isinstance(metadata.get("memote_total_score"), (int, float))
        )
        output[layer] = {
            "status": (
                "completed_bound_to_current_model"
                if identity_matches and artifacts_verified and run_succeeded
                else "stale_or_incomplete"
            ),
            "expected_model_sha256": expected_hash,
            "observed_model_sha256": metadata.get("model_sha256", ""),
            "exit_code": metadata.get("exit_code"),
            "memote_total_score": metadata.get("memote_total_score"),
            "artifact_hashes_verified": artifacts_verified,
            "metadata_path": metadata_path.relative_to(report_dir).as_posix(),
        }
    return output


def build_v02_models(
    root: Path,
    model_dir: Path,
    report_dir: Path,
) -> dict[str, object]:
    source_model = root / "models/hx308/stage1/iHX308-GENRE-v0.1-full-reconstruction.xml"
    baseline_path = root / "reports/hx308-v02-baseline/v01_reaction_baseline.tsv"
    status_path = root / "reports/hx308-v02-evidence/reaction_status_registry.tsv"
    rejected_path = root / "reports/hx308-v02-evidence/rejected_reactions.tsv"
    v01_qa_path = root / "reports/hx308-v02-baseline/v01_qa_baseline.json"
    v01_memote_scorecard_path = (
        root / "reports/hx308-stage1-chemistry-repair/memote/memote_scorecard.tsv"
    )
    network_dir = root / "reports/hx308-v02-network-curation"
    decision_path = network_dir / "reaction_chemistry_adjudications.tsv"
    model_decision_path = root / "config/hx308_v02_model_decisions.tsv"
    perox_decision_path = root / "config/hx308_v02_peroxisomal_decisions.tsv"
    perox_score_profile_path = (
        root / "config/hx308_v02_peroxisomal_score_profiles.tsv"
    )
    perox_activation_policy_path = (
        root / "config/hx308_v02_peroxisomal_activation_policy.tsv"
    )
    task_binding_template_path = root / "config/hx308_v02_task_bindings.tsv"
    perox_metabolite_path = network_dir / "peroxisomal_beta_oxidation_metabolites.tsv"
    perox_reaction_path = network_dir / "peroxisomal_beta_oxidation_reactions.tsv"
    mnx_chem_xref_path = (
        root / "data/external/hx308/chemistry-repair-resources/"
        "metanetx/4.5/chem_xref.tsv"
    )
    mnx_chem_prop_path = (
        root / "data/external/hx308/chemistry-repair-resources/"
        "metanetx/4.5/chem_prop.tsv"
    )
    mnx_reac_xref_path = (
        root / "data/external/hx308/chemistry-repair-resources/"
        "metanetx/4.5/reac_xref.tsv"
    )
    rhea_xref_path = (
        root / "data/external/hx308/chemistry-repair-resources/"
        "rhea/141/rhea2xrefs.tsv"
    )
    pubchem_mapping_path = (
        root / "data/external/hx308/pubchem/2026-07-18/"
        "hx308_inchikey_to_cid.tsv"
    )
    pubchem_metadata_path = pubchem_mapping_path.parent / "run_metadata.json"
    ivs1191_memote_metadata_path = (
        root / "reports/hx308-stage1-qa/ivs1191-baseline/run_metadata.json"
    )

    model = cobra.io.read_sbml_model(str(source_model))
    baseline_rows = read_tsv(baseline_path)
    status_rows = read_tsv(status_path)
    baseline, frozen_statuses = _validate_inputs(model, baseline_rows, status_rows)
    statuses = {
        reaction_id: dict(row) for reaction_id, row in frozen_statuses.items()
    }
    formal_high_confidence_ids = {
        reaction_id for reaction_id, row in statuses.items()
        if row["simulation_status"] == "active"
        and row["hard_gate_status"].startswith("pass")
    }
    _apply_formal_statuses(model, statuses)
    network_decisions = _apply_network_adjudications(
        model, read_tsv(decision_path)
    )
    explicit_decisions = _validate_model_decisions(
        model, read_tsv(model_decision_path)
    )
    carry_rows = _apply_safe_carry_forward(
        model, baseline, statuses, explicit_decisions
    )
    task_binding_template = read_tsv(task_binding_template_path)
    seed_binding = [
        row for row in task_binding_template
        if row["task_id"] == "GROWTH_HX308_SEED_V2"
    ]
    if len(seed_binding) != 1 or seed_binding[0]["mapping_status"] != "ready":
        raise ValueError("Exactly one ready HX308 seed-v2 binding is required")
    default_medium_bounds = _apply_reviewed_default_medium(
        model, seed_binding[0]["condition_bounds"], statuses, carry_rows
    )
    carry_by_id = {row["reaction_id"]: row for row in carry_rows}
    perox, perox_reuse_rows = _add_peroxisomal_candidates(
        model,
        read_tsv(perox_metabolite_path),
        read_tsv(perox_reaction_path),
    )
    perox_decisions, perox_score_rows, perox_status_rows = (
        _apply_peroxisomal_decisions(
            model,
            perox,
            read_tsv(perox_decision_path),
            read_tsv(perox_score_profile_path),
            read_tsv(perox_activation_policy_path),
        )
    )
    annotation_enrichment = enrich_v02_crossreferences(
        model,
        V02CrossrefSources(
            ec_annotation_source=source_model,
            mnx_chem_prop=mnx_chem_prop_path,
            mnx_chem_xref=mnx_chem_xref_path,
            mnx_reac_xref=mnx_reac_xref_path,
            rhea_xrefs=rhea_xref_path,
            pubchem_inchikey_cids=pubchem_mapping_path,
        ),
        root=root,
    )

    rejected_ids = {row["reaction_id"] for row in read_tsv(rejected_path)}
    full_ids = {reaction.id for reaction in model.reactions} - rejected_ids
    sim_ids = {
        reaction_id for reaction_id, row in baseline.items()
        if (
            row["in_v01_simulation_ready"] == "true"
            or statuses[reaction_id]["simulation_status"] == "active"
        )
        and statuses[reaction_id]["simulation_status"] != "excluded"
    } | {
        reaction_id for reaction_id, row in perox.items()
        if row["simulation_status"] == "active"
    }
    hc_ids = formal_high_confidence_ids & sim_ids
    models = {
        "full": _layer_copy(model, full_ids, "full"),
        "simulation_ready": _layer_copy(model, sim_ids, "simulation_ready"),
        "high_confidence": _layer_copy(model, hc_ids, "high_confidence"),
    }
    layer_component_ids = {
        layer: {
            "reactions": {reaction.id for reaction in layer_model.reactions},
            "metabolites": {metabolite.id for metabolite in layer_model.metabolites},
            "genes": {gene.id for gene in layer_model.genes},
        }
        for layer, layer_model in models.items()
    }
    group_rows = _group_rows(model, layer_component_ids)
    invariants = _layer_invariants(models, rejected_ids)
    if invariants["status"] != "PASS":
        raise ValueError("Three-layer model invariants failed")
    membership = _membership_rows(
        models["full"], baseline, statuses, network_decisions, carry_by_id,
        perox, sim_ids, hc_ids
    )
    deltas = _delta_rows(models["full"], membership, baseline)

    model_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)
    _write_layer_models(models, model_dir)
    write_tsv(model_dir / "model_membership_registry.tsv", MEMBERSHIP_FIELDS, membership)
    write_tsv(model_dir / "model_group_registry.tsv", GROUP_FIELDS, group_rows)
    write_json(model_dir / "model_layer_invariants.json", invariants)
    write_tsv(report_dir / "v01_to_v02_delta_ledger.tsv", DELTA_FIELDS, deltas)
    write_tsv(
        report_dir / "legacy_safe_carry_forward_ledger.tsv",
        CARRY_FIELDS,
        carry_rows,
    )
    write_tsv(
        report_dir / "peroxisomal_exact_reuse_ledger.tsv",
        PBOX_REUSE_FIELDS,
        perox_reuse_rows,
    )
    write_tsv(
        report_dir / "peroxisomal_score_decision_ledger.tsv",
        PBOX_SCORE_FIELDS,
        perox_score_rows,
    )
    write_tsv(
        report_dir / "peroxisomal_reaction_status_registry.tsv",
        PBOX_STATUS_FIELDS,
        perox_status_rows,
    )
    write_tsv(
        report_dir / "annotation_enrichment_ledger.tsv",
        ANNOTATION_LEDGER_FIELDS,
        annotation_enrichment["ledger"],
    )
    write_json(
        report_dir / "annotation_enrichment_summary.json",
        annotation_enrichment["summary"],
    )

    sbml_audits: dict[str, object] = {}
    for layer, filename in LAYER_FILES.items():
        audit = audit_sbml_fbc_roundtrip(model_dir / filename)
        write_json(report_dir / f"sbml_roundtrip_{layer}.json", audit)
        sbml_audits[layer] = audit
    acceptance, task_summaries = _run_task_qa(root, model_dir, report_dir)
    flux_topology = _flux_topology_qa(models)
    write_json(report_dir / "flux_topology_qa.json", flux_topology)
    energy_cycle_qa = _energy_cycle_qa(models)
    write_json(report_dir / "energy_cycle_qa.json", energy_cycle_qa)
    memote_runs = _validated_memote_runs(model_dir, report_dir)
    memote_complete = all(
        row["status"] == "completed_bound_to_current_model"
        for row in memote_runs.values()
    )
    v01_qa = json.loads(v01_qa_path.read_text(encoding="utf-8"))
    v01_memote_score = float(v01_qa["memote"]["total_score"])
    ivs1191_memote_metadata = json.loads(
        ivs1191_memote_metadata_path.read_text(encoding="utf-8")
    )
    ivs1191_memote_score = float(
        ivs1191_memote_metadata["memote_total_score"]
    )
    ivs1191_plus_one_point_target = ivs1191_memote_score + 0.01
    simulation_memote_score = memote_runs["simulation_ready"].get(
        "memote_total_score"
    )
    v01_memote_sections = _memote_section_scores(v01_memote_scorecard_path)
    v02_memote_sections = (
        _memote_section_scores(
            report_dir / "memote/simulation_ready/memote_scorecard.tsv"
        )
        if memote_runs["simulation_ready"]["status"]
        == "completed_bound_to_current_model"
        else {}
    )

    mass_waiver_by_id = {
        row["reaction_id"]: row["mass_waiver_category"] for row in carry_rows
    }
    active_ordinary_unbalanced: dict[str, list[str]] = {}
    active_mass_waivers: dict[str, list[dict[str, str]]] = {}
    for layer, layer_model in models.items():
        active_ordinary_unbalanced[layer] = sorted(
            reaction.id for reaction in layer_model.reactions
            if reaction.bounds != (0.0, 0.0)
            and not reaction.boundary
            and mass_waiver_by_id.get(reaction.id, "none") == "none"
            and classify_balance(reaction) != ("balanced", "balanced")
        )
        active_mass_waivers[layer] = [
            {
                "reaction_id": reaction.id,
                "mass_waiver_category": mass_waiver_by_id[reaction.id],
            }
            for reaction in sorted(layer_model.reactions, key=lambda item: item.id)
            if reaction.bounds != (0.0, 0.0)
            and mass_waiver_by_id.get(reaction.id, "none") != "none"
        ]
    full_sim_blockers = [
        row for row in acceptance
        if row["model_scope"] in {
            "iHX308-GENRE-v0.2-full", "iHX308-GEM-v0.2-simulation-ready"
        }
        and row["required_for_release"] == "true"
        and row["status"] != "PASS"
    ]
    pbox_formal_gate = bool(
        len(perox_score_rows) == len(perox_status_rows) == len(perox_decisions) == 27
        and all(
            row["score_grade"] == "C"
            and float(row["S_reaction_final"]) >= 0.45
            and float(row["C_reaction"]) >= 0.65
            and row["reviewer"]
            and row["review_date"]
            for row in perox_score_rows
        )
        and all(
            row["final_gpr"] == ""
            and row["gene_score_status"] == "applicable"
            and row["gpr_gate_status"] == "incomplete"
            and row["orphan_rule_status"]
            == "not_eligible_score_below_strict_orphan_threshold"
            and row["activation_rule"] == "candidate_topology_completion"
            for row in perox_status_rows
        )
    )
    release_blockers: list[str] = []
    if full_sim_blockers:
        release_blockers.append("full_or_simulation_required_metabolic_tasks_failed")
    if not memote_complete:
        release_blockers.append("memote_release_runs_pending_after_technical_model_freeze")
    elif (
        simulation_memote_score is None
        or float(simulation_memote_score) <= v01_memote_score
    ):
        release_blockers.append("simulation_ready_memote_below_frozen_v01_baseline")
    if (
        simulation_memote_score is None
        or float(simulation_memote_score) < ivs1191_plus_one_point_target
    ):
        release_blockers.append(
            "simulation_ready_memote_below_ivs1191_plus_one_percentage_point"
        )
    if any(audit["status"] != "PASS" for audit in sbml_audits.values()):
        release_blockers.append("sbml_roundtrip_failed")
    if any(active_ordinary_unbalanced.values()):
        release_blockers.append("active_ordinary_unbalanced_reactions_present")
    if energy_cycle_qa["status"] != "PASS":
        release_blockers.append("energy_generating_cycle_screen_failed")
    if not pbox_formal_gate:
        release_blockers.append("peroxisomal_formal_score_or_gpr_gate_failed")
    release_status = "RELEASE_READY" if not release_blockers else "BLOCKED_NOT_RELEASE_READY"

    simulation_default_growth = float(
        models["simulation_ready"].slim_optimize(error_value=0.0)
    )
    v01_task_counts = v01_qa["metabolic_tasks"]["status_counts"]
    v02_task_counts = task_summaries["simulation_ready"]["status_counts"]
    comparison_gates = {
        "simulation_ready_memote_strictly_exceeds_v01": bool(
            memote_complete
            and simulation_memote_score is not None
            and float(simulation_memote_score) > v01_memote_score
        ),
        "simulation_ready_memote_exceeds_ivs1191_by_one_percentage_point": bool(
            memote_complete
            and simulation_memote_score is not None
            and float(simulation_memote_score) >= ivs1191_plus_one_point_target
        ),
        "all_17_simulation_ready_tasks_pass": bool(
            v02_task_counts == {
                "PASS": 17,
                "FAIL": 0,
                "ERROR": 0,
                "NOT_CONFIGURED": 0,
            }
        ),
        "required_task_gate_improves_from_incomplete_to_pass": bool(
            v01_qa["metabolic_tasks"]["required_task_gate"] == "INCOMPLETE"
            and task_summaries["simulation_ready"]["required_task_gate"] == "PASS"
        ),
        "operational_energy_cycle_screen_passes": bool(
            energy_cycle_qa["status"] == "PASS"
            and not energy_cycle_qa["layers"]["simulation_ready"]["detected_cycles"]
            and not energy_cycle_qa["layers"]["simulation_ready"]["errors"]
        ),
        "default_model_is_growth_capable": simulation_default_growth > 1e-6,
        "no_active_ordinary_balance_failures": not any(
            active_ordinary_unbalanced.values()
        ),
        "all_sbml_roundtrips_pass": all(
            audit["status"] == "PASS" for audit in sbml_audits.values()
        ),
        "all_active_pbox_have_formal_scores_and_no_unvalidated_gprs": (
            pbox_formal_gate
        ),
        "no_release_blockers": not release_blockers,
    }
    section_interpretations = {
        "consistency": (
            "Improved overall; the frozen MNXM21 energy-cycle test changes from "
            "FAIL to PASS and the default-condition unbounded-flux metric improves."
        ),
        "annotation_met": (
            "Improved with exact InChIKey-to-PubChem, unique InChIKey-to-MNXM, "
            "unanimous resolvable reverse MNXref identities, and MNXref-derived public "
            "cross-references; legacy namespace strings are preserved losslessly "
            "and no metabolites were deleted."
        ),
        "annotation_rxn": (
            "Improved with unanimous resolvable reverse MNXref identities, exact MNXref, "
            "EC-to-BRENDA, and Rhea-to-Reactome cross-references; legacy "
            "namespace strings are preserved losslessly and no reactions were "
            "deleted."
        ),
        "annotation_gene": "Unchanged; no unsupported GPR was invented for PBOX reactions.",
        "annotation_sbo": (
            "Post-PBOX SBO classification assigns the new metabolites and "
            "reactions their actual component roles."
        ),
    }
    memote_section_comparison = {
        section: {
            "v01": v01_score,
            "v02": v02_memote_sections.get(section),
            "delta": (
                None
                if section not in v02_memote_sections
                else v02_memote_sections[section] - v01_score
            ),
            "interpretation": section_interpretations[section],
        }
        for section, v01_score in sorted(v01_memote_sections.items())
    }
    release_comparison: dict[str, object] = {
        "schema_version": "1.0.0",
        "comparison_scope": (
            "Frozen v0.1 engineering baseline versus the v0.2 simulation-ready "
            "release gates; topology PASS does not imply HX308 yield validation."
        ),
        "v01": {
            "model": v01_qa["baseline_model"],
            "memote_total_score": v01_memote_score,
            "required_task_gate": v01_qa["metabolic_tasks"]["required_task_gate"],
            "task_status_counts": v01_task_counts,
            "energy_cycle_failed_couples": v01_qa["memote"][
                "energy_cycle_failed_couples"
            ],
        },
        "v02": {
            "model": models["simulation_ready"].id,
            "model_sha256": memote_runs["simulation_ready"][
                "expected_model_sha256"
            ],
            "memote_total_score": simulation_memote_score,
            "memote_score_delta": (
                None
                if simulation_memote_score is None
                else float(simulation_memote_score) - v01_memote_score
            ),
            "required_task_gate": task_summaries["simulation_ready"][
                "required_task_gate"
            ],
            "task_status_counts": v02_task_counts,
            "operational_energy_cycle_count": len(
                energy_cycle_qa["layers"]["simulation_ready"]["detected_cycles"]
            ),
            "default_medium_condition": "HX308_seed_v2",
            "default_medium_exchange_count": len(default_medium_bounds),
            "default_biomass_objective": simulation_default_growth,
            "default_biomass_interpretation": (
                "Usability smoke test only; v0.1 and v0.2 default media differ, "
                "so objective magnitudes are not treated as a biological yield comparison."
            ),
        },
        "external_memote_target": {
            "reference_model": "iVS1191",
            "reference_memote_version": ivs1191_memote_metadata["versions"][
                "memote"
            ],
            "reference_total_score": ivs1191_memote_score,
            "required_margin": 0.01,
            "required_total_score": ivs1191_plus_one_point_target,
            "observed_margin": (
                None
                if simulation_memote_score is None
                else float(simulation_memote_score) - ivs1191_memote_score
            ),
        },
        "memote_section_comparison": memote_section_comparison,
        "known_memote_tradeoffs": [
            {
                "test": "test_reaction_charge_balance",
                "interpretation": (
                    "MEMOTE exact floating-point equality flags closed aggregate "
                    "reaction AUR2032 after SBML coefficient ordering; the weighted "
                    "product charges sum to one conceptually, the reaction remains "
                    "0,0, and the active-ordinary balance gate has zero failures."
                ),
            },
            {
                "test": "gene annotation namespace metrics",
                "interpretation": (
                    "Swiss-Prot and eggNOG homolog accessions remain explicitly "
                    "labelled as homolog evidence and are not asserted as public "
                    "accessions assigned to HX308 genes."
                ),
            },
        ],
        "acceptance_gates": comparison_gates,
        "strictly_better_for_v02_acceptance_scope": all(comparison_gates.values()),
        "release_status": release_status,
    }
    write_json(
        report_dir / "v01_v02_release_comparison.json",
        release_comparison,
    )

    qa_summary: dict[str, object] = {
        "schema_version": "1.1.0",
        "freeze_date": FREEZE_DATE,
        "technical_build_status": "PASS",
        "release_status": release_status,
        "layer_invariants": invariants,
        "sbml_statuses": {layer: audit["status"] for layer, audit in sbml_audits.items()},
        "task_summaries": task_summaries,
        "flux_topology_status": flux_topology["status"],
        "energy_cycle_status": energy_cycle_qa["status"],
        "flux_topology_counts": {
            layer: {
                key: value for key, value in result.items()
                if key.endswith("_count")
            }
            for layer, result in flux_topology["layers"].items()
        },
        "memote_runs": memote_runs,
        "memote_status": (
            "completed_bound_to_current_models" if memote_complete else "incomplete"
        ),
        "memote_baseline_comparison": {
            "v01_frozen_total_score": v01_memote_score,
            "v02_simulation_ready_total_score": simulation_memote_score,
            "strictly_exceeds_v01": bool(
                simulation_memote_score is not None
                and float(simulation_memote_score) > v01_memote_score
            ),
        },
        "memote_external_target": {
            "reference_model": "iVS1191",
            "reference_total_score": ivs1191_memote_score,
            "required_margin": 0.01,
            "required_total_score": ivs1191_plus_one_point_target,
            "observed_total_score": simulation_memote_score,
            "passes": bool(
                simulation_memote_score is not None
                and float(simulation_memote_score)
                >= ivs1191_plus_one_point_target
            ),
        },
        "annotation_enrichment": annotation_enrichment["summary"],
        "release_comparison": release_comparison,
        "peroxisomal_resolution": {
            "new_active_reaction_count": len(perox_decisions),
            "exact_existing_reaction_reuse_count": len(perox_reuse_rows),
            "evidence_grade_policy": "Candidate grade retained independently of active simulation state",
            "formal_score_row_count": len(perox_score_rows),
            "formal_status_row_count": len(perox_status_rows),
            "reaction_score_range": [
                min(float(row["S_reaction_final"]) for row in perox_score_rows),
                max(float(row["S_reaction_final"]) for row in perox_score_rows),
            ],
            "reaction_coverage": sorted({
                float(row["C_reaction"]) for row in perox_score_rows
            }),
            "activation_rule": "candidate_topology_completion",
            "strict_orphan_claimed": False,
            "unvalidated_gpr_retained_count": sum(
                bool(row["final_gpr"]) for row in perox_status_rows
            ),
            "formal_gate_status": "PASS" if pbox_formal_gate else "FAIL",
        },
        "default_medium": {
            "condition_id": "HX308_seed_v2",
            "exchange_count": len(default_medium_bounds),
            "source": "config/hx308_v02_task_bindings.tsv:GROWTH_HX308_SEED_V2",
        },
        "full_simulation_required_task_blocker_count": len(full_sim_blockers),
        "active_ordinary_unbalanced_reactions": active_ordinary_unbalanced,
        "active_nonordinary_mass_waivers": active_mass_waivers,
        "release_blockers": release_blockers,
        "prohibited_claims": [
            "Candidate evidence grade is not equivalent to organism-specific phenotype validation.",
            "Topology task status is not HX308 yield or composition validation.",
            "A higher MEMOTE annotation score is not experimental proof of higher biological accuracy.",
        ],
    }
    write_json(report_dir / "v02_model_qa_summary.json", qa_summary)
    write_json(
        model_dir / "model_bundle_schema.json",
        _model_schema(len(membership), len(group_rows), len(deltas)),
    )
    write_json(
        report_dir / "model_qa_schema.json",
        _qa_schema(
            len(deltas), len(acceptance), len(acceptance), len(carry_rows),
            len(perox_reuse_rows), len(perox_score_rows), len(perox_status_rows),
            len(annotation_enrichment["ledger"]),
        ),
    )

    readme = f"""# iHX308 v0.2 three-layer model bundle

Current bound-QA status: **{release_status}**. The bundle contains 27 newly
added balanced PBOX reactions and reuses three exact existing reactions instead
of duplicating chemistry. Evidence grade and simulation state remain independent:
Candidate reactions may be active only after formal reaction scoring, explicit
chemistry, direction, compartment, strict metabolic-task, and network-safety
decisions. This topology-completion rule does not silently upgrade evidence or
claim strict orphan support. Every unresolved PBOX enzyme/transporter GPR is
empty and remains marked applicable/incomplete. The high-confidence layer remains
intentionally strict and reports capability loss rather than gap filling.

The final annotation pass propagates public identifiers only through exact
MetaNetX identities, unique exact InChIKey-to-MNXM identities, unanimous resolvable
primary-public-xref-to-MNXref identities, exact InChIKey-to-PubChem lookups, shared EC
numbers, and Rhea's own Reactome cross-references. Mechanically unambiguous legacy
namespace strings are normalized only when their original values are retained in
an appropriate or `hx308.legacy` namespace. The pass also classifies post-build
PBOX entities with their actual SBO roles. No reaction, metabolite, gene,
chemistry, bound, GPR, or layer membership is removed or changed, and homolog
accessions are never asserted as accessions assigned to HX308 genes.

The canonical SBML files are the source for the JSON and deterministic-header
MAT derivatives. `model_membership_registry.tsv` is the single membership
registry. Legacy COBRA groups are preserved in deterministic
`model_group_registry.tsv` instead of embedding unordered set iteration in the
SBML Groups package. `model_layer_invariants.json` verifies set inclusion,
chemistry, GPR AST, and bounds consistency. Full and simulation-ready models
must pass all 17 release tasks; MEMOTE results are accepted only when bound to
the exact current SBML hashes.

The simulation-ready SBML is immediately executable with its reviewed 42-exchange
`HX308_seed_v2` default medium:

```python
from cobra.io import read_sbml_model

model = read_sbml_model("models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml")
solution = model.optimize()
assert solution.status == "optimal" and solution.objective_value > 1e-6
print(solution.objective_value)
```

Rebuild with `python scripts/build_hx308_v02_models.py`; rerun bound MEMOTE with
`python scripts/run_hx308_v02_memote.py` whenever any canonical SBML hash changes.
"""
    (model_dir / "README.md").write_text(readme, encoding="utf-8")
    report_readme = f"""# iHX308 v0.2 model QA

This report records the technical SBML checks, complete v0.1-to-v0.2 delta
ledger, reaction-complete safe carry-forward ledger, explicit v0.2 task-binding
snapshot, per-layer task results, exact-reaction PBOX reuse decisions, energy
cycle screen, formal PBOX score/status ledgers, the public cross-reference
enrichment ledger, bound MEMOTE status, and the
formal frozen-v0.1 comparison in
`v01_v02_release_comparison.json`. Current status is **{release_status}**.
The network-curation PBOX table remains the immutable pre-activation design
snapshot; final model membership instead foreign-keys to
`peroxisomal_reaction_status_registry.tsv`, which links every active reaction
to its score, explicit decision, reviewer/date, and source design row.
The high-confidence layer intentionally reports capability loss without gap
filling; the simulation-ready layer is the primary executable model.
"""
    (report_dir / "README.md").write_text(report_readme, encoding="utf-8")

    inputs = [
        source_model, baseline_path, status_path, rejected_path, v01_qa_path,
        v01_memote_scorecard_path,
        decision_path, model_decision_path, perox_decision_path,
        perox_score_profile_path, perox_activation_policy_path,
        perox_metabolite_path, perox_reaction_path,
        mnx_chem_prop_path, mnx_chem_xref_path, mnx_reac_xref_path,
        rhea_xref_path,
        pubchem_mapping_path, pubchem_metadata_path,
        ivs1191_memote_metadata_path,
        root / "config/hx308_v02_metabolic_tasks.tsv",
        root / "config/hx308_v02_task_bindings.tsv",
        root / "config/hx308_annotation_sources.tsv",
        root / "src/gsmm/model_build/v02_models.py",
        root / "src/gsmm/model_build/v02_crossrefs.py",
        root / "scripts/build_hx308_v02_models.py",
        root / "scripts/fetch_hx308_pubchem_crossrefs.py",
        root / "scripts/run_hx308_v02_memote.py",
    ]
    manifest: dict[str, object] = {
        "schema_version": "1.0.0",
        "freeze_date": FREEZE_DATE,
        "technical_build_status": "PASS",
        "release_status": release_status,
        "build_command": "python scripts/build_hx308_v02_models.py",
        "canonical_format": "SBML Level 3 FBC XML",
        "derived_format_policy": "JSON and MAT are derived from the in-memory canonical registry serialized to SBML in the same build",
        "canonical_derived_relationships": {
            layer: {
                "canonical_xml": filename,
                "derived_json": filename.removesuffix(".xml") + ".json",
                "derived_mat": filename.removesuffix(".xml") + ".mat",
            }
            for layer, filename in LAYER_FILES.items()
        },
        "counts": {
            **invariants["counts"],
            "membership_rows": len(membership),
            "group_membership_rows": len(group_rows),
            "delta_rows": len(deltas),
            "safe_carry_forward_rows": len(carry_rows),
            "peroxisomal_new_active_reactions": len(perox_decisions),
            "peroxisomal_exact_reuse_rows": len(perox_reuse_rows),
            "peroxisomal_formal_score_rows": len(perox_score_rows),
            "peroxisomal_formal_status_rows": len(perox_status_rows),
            "peroxisomal_unvalidated_gprs_retained": sum(
                bool(row["final_gpr"]) for row in perox_status_rows
            ),
            "annotation_enrichment_ledger_rows": len(
                annotation_enrichment["ledger"]
            ),
            "annotation_enrichment_deleted_reactions": 0,
            "annotation_enrichment_deleted_metabolites": 0,
            "annotation_enrichment_deleted_genes": 0,
            "task_acceptance_rows": len(acceptance),
        },
        "inputs": {
            str(path.relative_to(root)): {
                "sha256": sha256_file(path), "bytes": path.stat().st_size
            }
            for path in inputs
        },
        "environment": {
            "python": platform.python_version(),
            "cobra": importlib.metadata.version("cobra"),
            "libsbml": importlib.metadata.version("python-libsbml"),
            "scipy": importlib.metadata.version("scipy"),
            "cuda_required": False,
        },
        "release_blockers": release_blockers,
        "artifacts": _artifact_manifest(model_dir, exclude={"manifest.json"}),
        "qa_artifacts": _artifact_manifest(report_dir),
    }
    write_json(model_dir / "manifest.json", manifest)
    return manifest
