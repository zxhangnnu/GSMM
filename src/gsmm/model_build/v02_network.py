"""Build the iHX308 v0.2 network-curation checkpoint.

This module turns targeted literature, sequence, chemistry, GPR, compartment,
and topology decisions into a deterministic pre-model registry. It rejects
active records with any incomplete hard gate, rejects GPR passes without a
manually accepted formal gene score, and requires activation-ready formal
reaction status plus manual reaction approval. No protein sequence is written
to the report bundle.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import platform
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from cobra import Metabolite, Reaction
from cobra.io import load_json_model


FREEZE_DATE = "2026-07-17"

PUBLIC_REFERENCE_FIELDS = (
    "evidence_id", "reference_entity", "source_database", "reference_accession",
    "source_locator", "source_url", "accessed", "license_status", "evidence_kind",
    "hx308_gene_id", "hx308_sequence_sha256", "reference_sequence_sha256",
    "percent_identity", "alignment_length", "hx308_length", "reference_length",
    "hx308_coverage_pct", "reference_coverage_pct", "evalue", "bitscore",
    "observation_status", "supported_claim", "prohibited_inference",
    "local_sequence_validation", "reference_metric_validation",
)

GENE_DECISION_FIELDS = (
    "decision_id", "reaction_id", "gene_id", "decision", "proposed_role",
    "supported_substrate_scope", "evidence_status", "evidence_sources",
    "protein_length", "sequence_sha256", "eggnog_ko_ids", "interpro_accessions",
    "deeploc_prediction_label", "deeploc_membrane_type", "tmbed_alpha_tm_count",
    "provisional_compartment", "localization_evidence_status", "validation_status",
    "rationale",
)

REACTION_DECISION_FIELDS = (
    "decision_id", "reaction_id", "blueprint_id", "action", "equation_before",
    "equation_after", "bounds_before", "bounds_after", "gpr_before", "gpr_after",
    "evidence_status", "gene_score_status", "gpr_gate_status",
    "gpr_gate_detail", "gpr_not_applicable_reason", "formal_score_decision_ids",
    "formal_reaction_status_id", "manual_reaction_decision_id",
    "proposed_simulation_status", "identity_gate", "mass_gate", "charge_gate",
    "direction_gate", "compartment_gate", "transport_gate", "complex_gate",
    "network_safety_gate", "mass_balance_after", "chemistry_sha256",
    "evidence_sources", "decision_status", "rationale",
)

PEROX_METABOLITE_FIELDS = (
    "metabolite_id", "name", "formula", "charge", "compartment",
    "model_presence_before", "validation_status", "source_chain_lengths",
)

PEROX_REACTION_FIELDS = (
    "reaction_id", "name", "chain_length", "reaction_role", "equation",
    "design_direction", "lower_bound", "upper_bound", "gpr", "evidence_status",
    "gene_score_status", "gpr_gate_status", "gpr_gate_detail",
    "proposed_simulation_status", "identity_gate", "mass_gate", "charge_gate",
    "direction_gate", "compartment_gate", "transport_gate", "complex_gate",
    "network_safety_gate", "mass_balance", "chemistry_sha256",
    "evidence_sources", "decision_status", "rationale",
)

BLUEPRINT_ADJUDICATION_FIELDS = (
    "blueprint_id", "domain", "module", "required_for_v02", "candidate_reaction_count",
    "active_candidate_count", "active_balanced_count", "completion_status_before",
    "candidate_reaction_ids", "adjudication_status", "proposed_reaction_ids",
    "proposed_simulation_action", "remaining_blocker", "prohibited_inference",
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


def _chemistry_sha(reaction: Reaction) -> str:
    signature = ";".join(
        f"{metabolite.id}:{coefficient:.12g}"
        for metabolite, coefficient in sorted(
            reaction.metabolites.items(), key=lambda item: item[0].id
        )
    )
    return hashlib.sha256(signature.encode()).hexdigest()


def _balance_text(balance: Mapping[str, float]) -> str:
    if not balance:
        return "balanced"
    return ";".join(f"{key}={value:.12g}" for key, value in sorted(balance.items()))


def _bounds_text(lower: float, upper: float) -> str:
    return f"{lower:.12g},{upper:.12g}"


def _reaction_from_equation(model: Any, identifier: str, equation: str) -> Reaction:
    scratch = model.copy()
    reaction = Reaction(f"__v02_network_{identifier}")
    scratch.add_reactions([reaction])
    reaction.build_reaction_from_string(equation)
    return reaction


def validate_public_reference_evidence(
    root: Path, rows: Sequence[Mapping[str, str]]
) -> list[dict[str, str]]:
    if len({row["evidence_id"] for row in rows}) != len(rows):
        raise ValueError("public reference evidence IDs are not unique")
    localization = {
        row["gene_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-localization/localization_consensus.tsv"
        )
    }
    output: list[dict[str, str]] = []
    for source in rows:
        row = dict(source)
        gene_id = row["hx308_gene_id"]
        if gene_id not in localization:
            raise ValueError(f"public evidence references unknown HX308 gene {gene_id}")
        local = localization[gene_id]
        if local["sequence_sha256"] != row["hx308_sequence_sha256"]:
            raise ValueError(f"public evidence sequence drift for {gene_id}")
        if local["protein_length"] != row["hx308_length"]:
            raise ValueError(f"public evidence length drift for {gene_id}")
        alignment = int(row["alignment_length"])
        hx_length = int(row["hx308_length"])
        reference_length = int(row["reference_length"])
        expected_hx_coverage = 100.0 * alignment / hx_length
        expected_reference_coverage = 100.0 * alignment / reference_length
        if abs(float(row["hx308_coverage_pct"]) - expected_hx_coverage) > 0.001:
            raise ValueError(f"HX308 coverage arithmetic mismatch for {row['evidence_id']}")
        if abs(float(row["reference_coverage_pct"]) - expected_reference_coverage) > 0.001:
            raise ValueError(f"reference coverage arithmetic mismatch for {row['evidence_id']}")
        if row["observation_status"] == "support":
            if float(row["percent_identity"]) < 80 or expected_reference_coverage < 90:
                raise ValueError("functional close-strain support is not full-length/high-identity")
        elif row["observation_status"] == "fragment_only":
            if expected_reference_coverage >= 25:
                raise ValueError("fragment-only classical Ole1 search exceeds frozen cutoff")
        else:
            raise ValueError(f"unsupported public evidence state {row['observation_status']}")
        if any("sequence" == field.lower() for field in row):
            raise ValueError("sequence strings must never enter the public evidence ledger")
        row["local_sequence_validation"] = "sha256_and_length_match_frozen_proteome"
        row["reference_metric_validation"] = "alignment_metrics_arithmetically_valid"
        output.append(row)
    return output


def _annotation_indexes(root: Path) -> tuple[dict[str, str], dict[str, str]]:
    ko_rows = read_tsv(root / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv")
    interpro_rows = read_tsv(
        root
        / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv"
    )
    return (
        {row["gene_id"]: row["eggnog_ko_ids"] for row in ko_rows},
        {row["gene_id"]: row["interpro_accessions"] for row in interpro_rows},
    )


def build_gene_decisions(
    root: Path, model: Any, rows: Sequence[Mapping[str, str]]
) -> list[dict[str, str]]:
    if len({row["decision_id"] for row in rows}) != len(rows):
        raise ValueError("network gene decision IDs are not unique")
    localization = {
        row["gene_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-localization/localization_consensus.tsv"
        )
    }
    ko_index, interpro_index = _annotation_indexes(root)
    public_ids = {
        row["evidence_id"]
        for row in read_tsv(root / "config/hx308_v02_public_reference_evidence.tsv")
    }
    output: list[dict[str, str]] = []
    for source in rows:
        row = dict(source)
        gene_id = row["gene_id"]
        if gene_id not in localization:
            raise ValueError(f"unknown gene decision target {gene_id}")
        if row["reaction_id"] in model.reactions:
            reaction = model.reactions.get_by_id(row["reaction_id"])
            current_members = {gene.id for gene in reaction.genes}
            if row["decision"] in {
                "remove_false_gpr", "remove_substrate_unsupported_gpr"
            } and gene_id not in current_members:
                raise ValueError(f"{gene_id} is not in current GPR for {reaction.id}")
        if "PREF" in row["evidence_sources"]:
            referenced = {
                token for token in row["evidence_sources"].split(";") if token.startswith("PREF")
            }
            if not referenced <= public_ids:
                raise ValueError(f"unknown public evidence in {row['decision_id']}")
        local = localization[gene_id]
        row.update({
            "protein_length": local["protein_length"],
            "sequence_sha256": local["sequence_sha256"],
            "eggnog_ko_ids": ko_index.get(gene_id, ""),
            "interpro_accessions": interpro_index.get(gene_id, ""),
            "deeploc_prediction_label": local["deeploc_prediction_label"],
            "deeploc_membrane_type": local["deeploc_membrane_type"],
            "tmbed_alpha_tm_count": local["tmbed_alpha_tm_count"],
            "provisional_compartment": local["provisional_compartment"],
            "localization_evidence_status": local["localization_evidence_status"],
            "validation_status": "source_facts_match_frozen_localization_and_annotation",
        })
        output.append(row)

    facts = {row["gene_id"]: row for row in output}
    if facts["A8249"]["eggnog_ko_ids"] != "K22377":
        raise ValueError("A8249 listerin KO correction is no longer supported")
    if facts["A8249"]["tmbed_alpha_tm_count"] != "0":
        raise ValueError("A8249 unexpectedly acquired a transmembrane topology")
    if int(facts["A7740"]["tmbed_alpha_tm_count"]) < 4:
        raise ValueError("A7740 no longer has membrane-desaturase topology")
    if "Endoplasmic reticulum" not in facts["A7740"]["deeploc_prediction_label"]:
        raise ValueError("A7740 no longer has ER support")
    if int(facts["A6271"]["tmbed_alpha_tm_count"]) < 8:
        raise ValueError("A6271 no longer has multipass PSS topology")
    if int(facts["A7909"]["protein_length"]) >= 100:
        raise ValueError("A7909 truncation decision needs re-review")
    return output


def build_reaction_decisions(
    root: Path, model: Any, rows: Sequence[Mapping[str, str]]
) -> list[dict[str, str]]:
    if len({row["decision_id"] for row in rows}) != len(rows):
        raise ValueError("network reaction decision IDs are not unique")
    score_decisions = {
        row["decision_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-evidence/score_decision_ledger.tsv"
        )
    }
    reaction_statuses = {
        row["status_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-evidence/reaction_status_registry.tsv"
        )
    }
    manual_decisions = {
        row["curation_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-evidence/curation_decisions.tsv"
        )
    }
    modeling_roles = {
        row["reaction_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-evidence/modeling_construct_gate.tsv"
        )
    }
    orphan_roles = {
        row["reaction_id"]: row
        for row in read_tsv(
            root / "reports/hx308-v02-evidence/orphan_reaction_registry.tsv"
        )
    }
    output: list[dict[str, str]] = []
    for source in rows:
        row = dict(source)
        if row["reaction_id"] not in model.reactions:
            raise ValueError(f"unknown reaction decision target {row['reaction_id']}")
        current = model.reactions.get_by_id(row["reaction_id"])
        equation = row["proposed_equation"] or current.reaction
        proposed = _reaction_from_equation(model, row["reaction_id"], equation)
        proposed.lower_bound = float(row["proposed_lower_bound"])
        proposed.upper_bound = float(row["proposed_upper_bound"])
        proposed.gene_reaction_rule = row["proposed_gpr"]
        simulation_status = row["proposed_simulation_status"]
        if simulation_status not in {"active", "inactive_retained", "excluded"}:
            raise ValueError(
                f"invalid simulation status for {row['reaction_id']}: "
                f"{simulation_status}"
            )
        evidence_status = row["evidence_status"]
        if evidence_status not in {
            "Verified", "Supported", "Orphan-biological", "Candidate", "Rejected"
        }:
            raise ValueError(
                f"invalid evidence status for {row['reaction_id']}: {evidence_status}"
            )
        if evidence_status == "Candidate" and simulation_status != "inactive_retained":
            raise ValueError(
                f"Candidate reaction must remain inactive retained: {row['reaction_id']}"
            )
        if evidence_status == "Rejected" and simulation_status != "excluded":
            raise ValueError(f"Rejected reaction must be excluded: {row['reaction_id']}")
        if simulation_status == "excluded" and evidence_status != "Rejected":
            raise ValueError(
                f"only Rejected reactions may be excluded here: {row['reaction_id']}"
            )
        if simulation_status != "active" and (
            proposed.lower_bound != 0 or proposed.upper_bound != 0
        ):
            raise ValueError(
                f"non-active reaction must have zero bounds: {row['reaction_id']}"
            )
        proposed_genes = {gene.id for gene in proposed.genes}
        gene_score_status = row["gene_score_status"]
        if gene_score_status not in {"applicable", "not_applicable"}:
            raise ValueError(
                f"invalid gene score status for {row['reaction_id']}: "
                f"{gene_score_status}"
            )
        if proposed_genes and gene_score_status != "applicable":
            raise ValueError(
                f"nonempty GPR requires gene_score_status=applicable: "
                f"{row['reaction_id']}"
            )
        if row["gpr_gate_status"] not in {
            "pass", "incomplete", "fail", "not_applicable"
        }:
            raise ValueError(
                f"invalid GPR gate status for {row['reaction_id']}: "
                f"{row['gpr_gate_status']}"
            )
        if row["gpr_gate_status"] == "incomplete" and not row["gpr_gate_detail"]:
            raise ValueError(f"incomplete GPR gate lacks detail: {row['reaction_id']}")
        if row["gpr_gate_status"] == "pass" and not proposed_genes:
            raise ValueError(f"GPR pass requires a nonempty GPR: {row['reaction_id']}")
        if gene_score_status == "not_applicable":
            if row["gpr_gate_status"] != "not_applicable":
                raise ValueError(
                    f"gene not-applicable status requires a not-applicable GPR gate: "
                    f"{row['reaction_id']}"
                )
            if row["gpr_not_applicable_reason"] not in {
                "spontaneous", "diffusion", "modeling_construct"
            }:
                raise ValueError(
                    f"unapproved GPR not-applicable role: {row['reaction_id']}"
                )
            reason = row["gpr_not_applicable_reason"]
            if reason == "modeling_construct":
                role = modeling_roles.get(row["reaction_id"])
                if role is None or not role["gate_status"].startswith("pass_"):
                    raise ValueError(
                        f"modeling-construct GPR exemption lacks a passed role gate: "
                        f"{row['reaction_id']}"
                    )
            else:
                orphan = orphan_roles.get(row["reaction_id"])
                if (
                    orphan is None
                    or orphan["orphan_activation_eligible"] != "true"
                    or reason not in orphan["reaction_name"].lower()
                ):
                    raise ValueError(
                        f"{reason} GPR exemption lacks an eligible orphan role: "
                        f"{row['reaction_id']}"
                    )
        elif row["gpr_not_applicable_reason"]:
            raise ValueError(
                f"applicable gene gate cannot carry a not-applicable reason: "
                f"{row['reaction_id']}"
            )
        formal_score_ids = [
            token for token in row["formal_score_decision_ids"].split(";") if token
        ]
        balance = proposed.check_mass_balance()
        if row["mass_gate"] == "pass" and balance:
            raise ValueError(f"curated reaction is not mass balanced: {row['reaction_id']} {balance}")
        if row["charge_gate"] == "pass" and "charge" in balance:
            raise ValueError(f"curated reaction is not charge balanced: {row['reaction_id']}")
        if simulation_status == "active":
            if evidence_status not in {
                "Verified", "Supported", "Orphan-biological"
            }:
                raise ValueError(
                    f"active reaction has ineligible evidence status: "
                    f"{row['reaction_id']} {evidence_status}"
                )
            active_gates = {
                "identity": row["identity_gate"],
                "mass": row["mass_gate"],
                "charge": row["charge_gate"],
                "direction": row["direction_gate"],
                "compartment": row["compartment_gate"],
                "transport": row["transport_gate"],
                "complex": row["complex_gate"],
                "network_safety": row["network_safety_gate"],
            }
            if gene_score_status == "applicable":
                active_gates["gpr"] = row["gpr_gate_status"]
            if any(value != "pass" for value in active_gates.values()):
                raise ValueError(
                    f"active reaction has incomplete hard gates: "
                    f"{row['reaction_id']} {active_gates}"
                )
            if proposed.lower_bound == 0 and proposed.upper_bound == 0:
                raise ValueError(f"active reaction has zero bounds: {row['reaction_id']}")
        if row["gpr_gate_status"] == "pass":
            if not formal_score_ids:
                raise ValueError(
                    f"GPR pass lacks formal score decisions: {row['reaction_id']}"
                )
            accepted_genes: set[str] = set()
            for decision_id in formal_score_ids:
                if decision_id not in score_decisions:
                    raise ValueError(f"unknown formal score decision {decision_id}")
                score = score_decisions[decision_id]
                if score["reaction_id"] != row["reaction_id"]:
                    raise ValueError(
                        f"formal score decision targets another reaction: {decision_id}"
                    )
                if (
                    score["manual_decision"] != "accepted"
                    or not score["reviewer"]
                    or not score["review_date"]
                ):
                    raise ValueError(
                        f"formal score decision is not manually accepted: {decision_id}"
                    )
                accepted_genes.add(score["gene_id"])
            if proposed_genes and not proposed_genes <= accepted_genes:
                raise ValueError(
                    f"GPR leaves lack accepted formal scores: {row['reaction_id']}"
                )
        if simulation_status == "active":
            reaction_status_id = row["formal_reaction_status_id"]
            manual_decision_id = row["manual_reaction_decision_id"]
            if not reaction_status_id or reaction_status_id not in reaction_statuses:
                raise ValueError(
                    f"active reaction lacks a formal reaction status: {row['reaction_id']}"
                )
            reaction_status = reaction_statuses[reaction_status_id]
            if (
                reaction_status["reaction_id"] != row["reaction_id"]
                or reaction_status["hard_gate_status"] != "pass"
                or reaction_status["simulation_status"] != "active"
            ):
                raise ValueError(
                    f"formal reaction status is not activation-ready: "
                    f"{reaction_status_id}"
                )
            if not manual_decision_id or manual_decision_id not in manual_decisions:
                raise ValueError(
                    f"active reaction lacks a manual activation decision: "
                    f"{row['reaction_id']}"
                )
            manual_decision = manual_decisions[manual_decision_id]
            if (
                manual_decision["reaction_id"] != row["reaction_id"]
                or manual_decision["decision"] != "manual_activation_approved"
                or manual_decision["hard_gate_status"] != "pass"
                or manual_decision["simulation_status"] != "active"
                or not manual_decision["reviewer"]
                or not manual_decision["review_date"]
            ):
                raise ValueError(
                    f"manual reaction decision is not activation-ready: "
                    f"{manual_decision_id}"
                )
        output.append({
            "decision_id": row["decision_id"],
            "reaction_id": row["reaction_id"],
            "blueprint_id": row["blueprint_id"],
            "action": row["action"],
            "equation_before": current.reaction,
            "equation_after": proposed.reaction,
            "bounds_before": _bounds_text(*current.bounds),
            "bounds_after": _bounds_text(proposed.lower_bound, proposed.upper_bound),
            "gpr_before": current.gene_reaction_rule,
            "gpr_after": proposed.gene_reaction_rule,
            "evidence_status": row["evidence_status"],
            "gene_score_status": row["gene_score_status"],
            "gpr_gate_status": row["gpr_gate_status"],
            "gpr_gate_detail": row["gpr_gate_detail"],
            "gpr_not_applicable_reason": row["gpr_not_applicable_reason"],
            "formal_score_decision_ids": row["formal_score_decision_ids"],
            "formal_reaction_status_id": row["formal_reaction_status_id"],
            "manual_reaction_decision_id": row["manual_reaction_decision_id"],
            "proposed_simulation_status": row["proposed_simulation_status"],
            "identity_gate": row["identity_gate"],
            "mass_gate": row["mass_gate"],
            "charge_gate": row["charge_gate"],
            "direction_gate": row["direction_gate"],
            "compartment_gate": row["compartment_gate"],
            "transport_gate": row["transport_gate"],
            "complex_gate": row["complex_gate"],
            "network_safety_gate": row["network_safety_gate"],
            "mass_balance_after": _balance_text(balance),
            "chemistry_sha256": _chemistry_sha(proposed),
            "evidence_sources": row["evidence_sources"],
            "decision_status": row["decision_status"],
            "rationale": row["rationale"],
        })
    return output


def _ensure_metabolite(
    model: Any,
    identifier: str,
    name: str,
    formula: str,
    charge: int,
    compartment: str,
) -> tuple[Metabolite, str]:
    if identifier in model.metabolites:
        metabolite = model.metabolites.get_by_id(identifier)
        if metabolite.formula != formula or metabolite.charge != charge:
            raise ValueError(
                f"existing metabolite drift for {identifier}: "
                f"{metabolite.formula}/{metabolite.charge} != {formula}/{charge}"
            )
        if metabolite.compartment != compartment:
            raise ValueError(f"existing metabolite compartment drift for {identifier}")
        return metabolite, "present_matching"
    metabolite = Metabolite(
        identifier, name=name, formula=formula, charge=charge, compartment=compartment
    )
    model.add_metabolites([metabolite])
    return metabolite, "new_curated"


def _add_balanced_reaction(
    model: Any,
    identifier: str,
    name: str,
    stoichiometry: Mapping[str, float],
    gpr: str,
) -> Reaction:
    reaction = Reaction(identifier, name=name, lower_bound=0.0, upper_bound=1000.0)
    reaction.add_metabolites({
        model.metabolites.get_by_id(metabolite_id): coefficient
        for metabolite_id, coefficient in stoichiometry.items()
    })
    reaction.gene_reaction_rule = gpr
    model.add_reactions([reaction])
    balance = reaction.check_mass_balance()
    if balance:
        raise ValueError(f"peroxisomal reaction {identifier} is not balanced: {balance}")
    return reaction


def build_peroxisomal_design(
    model: Any, chain_rows: Sequence[Mapping[str, str]]
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    expected_chain_lengths = [16, 14, 12, 10, 8, 6, 4]
    if [int(row["chain_length"]) for row in chain_rows] != expected_chain_lengths:
        raise ValueError("peroxisomal beta-oxidation chain rows must run C16 to C4")
    scratch = model.copy()
    metabolite_sources: dict[str, set[str]] = {}
    metabolite_rows: dict[str, dict[str, str]] = {}

    def ensure(identifier: str, name: str, formula: str, charge: int = -4) -> None:
        _, presence = _ensure_metabolite(scratch, identifier, name, formula, charge, "x")
        metabolite_sources.setdefault(identifier, set())
        metabolite_rows[identifier] = {
            "metabolite_id": identifier,
            "name": name,
            "formula": formula,
            "charge": str(charge),
            "compartment": "x",
            "model_presence_before": presence,
            "validation_status": "formula_charge_compartment_validated",
            "source_chain_lengths": "",
        }

    ensure("c160[x]", "palmitate", "C16H31O2", -1)
    for row in chain_rows:
        chain = row["chain_length"]
        for stem in ("saturated", "enoyl", "hydroxy", "oxo"):
            identifier = row[f"{stem}_metabolite_id"]
            ensure(identifier, row[f"{stem}_name"], row[f"{stem}_formula"])
            metabolite_sources[identifier].add(chain)
        metabolite_sources.setdefault(row["product_metabolite_id"], set()).add(chain)

    for identifier, sources in metabolite_sources.items():
        if identifier in metabolite_rows:
            metabolite_rows[identifier]["source_chain_lengths"] = ";".join(
                sorted(sources, key=int, reverse=True)
            )

    reaction_rows: list[dict[str, str]] = []

    def add(
        identifier: str,
        name: str,
        chain: str,
        role: str,
        stoichiometry: Mapping[str, float],
        gpr: str,
        sources: str,
        rationale: str,
    ) -> None:
        reaction = _add_balanced_reaction(
            scratch, identifier, name, stoichiometry, gpr
        )
        reaction_rows.append({
            "reaction_id": identifier,
            "name": name,
            "chain_length": chain,
            "reaction_role": role,
            "equation": reaction.reaction,
            "design_direction": "forward_irreversible",
            "lower_bound": "0",
            "upper_bound": "0",
            "gpr": gpr,
            "evidence_status": "Candidate",
            "gene_score_status": "applicable",
            "gpr_gate_status": "incomplete",
            "gpr_gate_detail": (
                "pending_formal_score_and_substrate_adjudication"
                if gpr else "no_gene_or_orphan_approval"
            ),
            "proposed_simulation_status": "inactive_retained",
            "identity_gate": "pass",
            "mass_gate": "pass",
            "charge_gate": "pass",
            "direction_gate": "pass",
            "compartment_gate": "pending_gene_specific_adjudication" if gpr else "pending_orphan_adjudication",
            "transport_gate": "pending_model_build" if role != "transport" else "pending_orphan_transport_adjudication",
            "complex_gate": "pass",
            "network_safety_gate": "not_run_inactive_candidate",
            "mass_balance": "balanced",
            "chemistry_sha256": _chemistry_sha(reaction),
            "evidence_sources": sources,
            "decision_status": "chemistry_design_frozen_pending_evidence_scores_and_manual_activation",
            "rationale": rationale,
        })

    add(
        "PBOX_C16_IMPORT",
        "palmitoyl-CoA import and thioester cleavage, peroxisomal",
        "16",
        "transport",
        {
            "atp[c]": -1, "c160coa[c]": -1, "h2o[c]": -2,
            "adp[c]": 1, "c160[x]": 1, "coa[c]": 1, "h[c]": 2, "pi[c]": 1,
        },
        "",
        "iVS1191:AUR1577/AUR1585/AUR1624;iYali5:1774",
        "Close-strain ATP-dependent acyl-CoA import chemistry and an independent oleaginous-yeast free-fatty-acid transport mechanism support the topology; no HX308 transporter GPR is invented.",
    )
    add(
        "PBOX_C16_LIGASE",
        "long-chain acyl-CoA synthetase (palmitate), peroxisomal",
        "16",
        "entry_activation",
        {
            "atp[x]": -1, "c160[x]": -1, "coa[x]": -1,
            "amp[x]": 1, "c160coa[x]": 1, "ppi[x]": 1,
        },
        "A0978",
        "iVS1191:AUR1578/AUR1586/AUR1625;K01897;IPR;DeepLoc2.1",
        "A0978 is a cross-source-supported long-chain acyl-CoA synthetase with modern cytosol/peroxisome localization support.",
    )

    for row in chain_rows:
        chain = row["chain_length"]
        saturated = row["saturated_metabolite_id"]
        enoyl = row["enoyl_metabolite_id"]
        hydroxy = row["hydroxy_metabolite_id"]
        oxo = row["oxo_metabolite_id"]
        product = row["product_metabolite_id"]
        common_sources = row["evidence_sources"]
        add(
            f"PBOX_C{chain}_ACOX", f"acyl-CoA oxidase (C{chain}:0), peroxisomal",
            chain, "oxidation", {saturated: -1, "fad[x]": -1, enoyl: 1, "fadh2[x]": 1},
            row["acyl_coa_oxidase_gpr"], common_sources,
            "Balanced chain-specific extension of the existing HX308 peroxisomal acyl-CoA oxidase chemistry.",
        )
        add(
            f"PBOX_C{chain}_ECH", f"2-enoyl-CoA hydratase (C{chain}:0), peroxisomal",
            chain, "hydration", {enoyl: -1, "h2o[x]": -1, hydroxy: 1},
            row["hydratase_gpr"], common_sources,
            "Balanced chain-specific extension of the existing HX308 peroxisomal hydratase chemistry.",
        )
        add(
            f"PBOX_C{chain}_HADH", f"3-hydroxyacyl-CoA dehydrogenase (C{chain}:0), peroxisomal",
            chain, "dehydrogenation", {hydroxy: -1, "nad[x]": -1, oxo: 1, "h[x]": 1, "nadh[x]": 1},
            row["dehydrogenase_gpr"], common_sources,
            "Balanced chain-specific extension of the existing HX308 peroxisomal hydroxyacyl-CoA dehydrogenase chemistry.",
        )
        thiolysis = {oxo: -1, "coa[x]": -1, "accoa[x]": 1}
        thiolysis[product] = thiolysis.get(product, 0) + 1
        thiolysis_rationale = (
            "Balanced final thiolysis yields two acetyl-CoA molecules without a sink or shortcut."
            if chain == "4"
            else "Balanced chain-shortening thiolysis yields one acetyl-CoA and the next explicit saturated acyl-CoA."
        )
        add(
            f"PBOX_C{chain}_ACACT", f"acetyl-CoA C-acyltransferase (C{chain}:0), peroxisomal",
            chain, "thiolysis", thiolysis, row["thiolase_gpr"], common_sources,
            thiolysis_rationale,
        )

    if len(reaction_rows) != 30:
        raise ValueError("peroxisomal design must contain entry plus seven complete cycles")
    return (
        [metabolite_rows[key] for key in sorted(metabolite_rows)],
        reaction_rows,
    )


def build_blueprint_adjudications(
    root: Path,
    gap_rows: Sequence[Mapping[str, str]],
    perox_reactions: Sequence[Mapping[str, str]],
) -> list[dict[str, str]]:
    gap_index = {row["blueprint_id"]: row for row in gap_rows}
    if set(gap_index) != {"LIP010", "LIP020", "LIP026", "LIP032"}:
        raise ValueError("network gap decisions must cover the four frozen gaps")
    blueprint_rows = [
        *read_tsv(root / "reports/hx308-v02-blueprint-crosswalk/lipid_pathway_blueprint.tsv"),
        *read_tsv(root / "reports/hx308-v02-blueprint-crosswalk/terpenoid_pathway_blueprint.tsv"),
    ]
    perox_ids = ";".join(row["reaction_id"] for row in perox_reactions)
    output: list[dict[str, str]] = []
    for source in blueprint_rows:
        gap = gap_index.get(source["blueprint_id"])
        if gap:
            proposed = gap["proposed_reaction_basis"]
            if source["blueprint_id"] == "LIP026":
                proposed = perox_ids
            adjudication_status = gap["adjudication_status"]
            action = gap["proposed_simulation_action"]
            blocker = gap["remaining_blocker"]
            prohibited = gap["prohibited_inference"]
        else:
            proposed = source["candidate_reaction_ids"]
            adjudication_status = "represented_requires_reaction_level_hard_gate_review"
            action = "carry_forward_current_membership_pending_final_registry"
            blocker = source["remaining_gate"] if "remaining_gate" in source else (
                "reaction_identity_direction_gpr_compartment_transport_network_safety"
            )
            prohibited = "Candidate representation is not final activation or HX308 experimental validation"
        output.append({
            "blueprint_id": source["blueprint_id"],
            "domain": source["domain"],
            "module": source["module"],
            "required_for_v02": source["required_for_v02"],
            "candidate_reaction_count": source["candidate_reaction_count"],
            "active_candidate_count": source["active_candidate_count"],
            "active_balanced_count": source["active_balanced_count"],
            "completion_status_before": source["completion_status"],
            "candidate_reaction_ids": source["candidate_reaction_ids"],
            "adjudication_status": adjudication_status,
            "proposed_reaction_ids": proposed,
            "proposed_simulation_action": action,
            "remaining_blocker": blocker,
            "prohibited_inference": prohibited,
        })
    if len(output) != 41 or len({row["blueprint_id"] for row in output}) != 41:
        raise ValueError("blueprint adjudication must cover all 41 frozen steps")
    return output


def _schema(outputs: Mapping[str, tuple[Sequence[str], Sequence[Mapping[str, str]]]]) -> dict[str, object]:
    primary_keys = {
        "public_reference_alignments.tsv": ["evidence_id"],
        "gene_reaction_corrections.tsv": ["decision_id"],
        "reaction_chemistry_adjudications.tsv": ["decision_id"],
        "peroxisomal_beta_oxidation_metabolites.tsv": ["metabolite_id"],
        "peroxisomal_beta_oxidation_reactions.tsv": ["reaction_id"],
        "network_gap_registry.tsv": ["blueprint_id"],
        "blueprint_gate_adjudications.tsv": ["blueprint_id"],
    }
    return {
        "schema_version": "1.0.0",
        "tables": {
            name: {
                "fields": list(fields),
                "primary_key": primary_keys[name],
                "row_count": len(rows),
            }
            for name, (fields, rows) in outputs.items()
        },
        "foreign_keys": [
            {"from": "gene_reaction_corrections.tsv.gene_id", "to": "reports/hx308-v02-localization/localization_consensus.tsv.gene_id"},
            {"from": "reaction_chemistry_adjudications.tsv.blueprint_id", "to": "blueprint_gate_adjudications.tsv.blueprint_id"},
            {"from": "network_gap_registry.tsv.blueprint_id", "to": "blueprint_gate_adjudications.tsv.blueprint_id"},
        ],
        "missing_values": "Empty GPR denotes an explicit unresolved/orphan decision, never an inferred gene; empty proposed reaction basis denotes a retained gap.",
        "enums": {
            "public_reference_alignments.tsv.observation_status": ["support", "fragment_only"],
            "reaction_chemistry_adjudications.tsv.proposed_simulation_status": ["inactive_retained"],
            "reaction_chemistry_adjudications.tsv.network_safety_gate": ["not_run_inactive_candidate"],
            "peroxisomal_beta_oxidation_reactions.tsv.evidence_status": ["Candidate"],
            "reaction_chemistry_adjudications.tsv.gpr_gate_status": ["incomplete"],
            "peroxisomal_beta_oxidation_reactions.tsv.design_direction": ["forward_irreversible"],
            "peroxisomal_beta_oxidation_reactions.tsv.gpr_gate_status": ["incomplete"],
            "peroxisomal_beta_oxidation_reactions.tsv.proposed_simulation_status": ["inactive_retained"],
            "peroxisomal_beta_oxidation_reactions.tsv.network_safety_gate": ["not_run_inactive_candidate"],
        },
    }


def build_network_curation_bundle(root: Path, output_dir: Path) -> dict[str, object]:
    full_path = root / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    model = load_json_model(full_path)
    public_config = root / "config/hx308_v02_public_reference_evidence.tsv"
    gene_config = root / "config/hx308_v02_network_gene_decisions.tsv"
    reaction_config = root / "config/hx308_v02_network_reaction_decisions.tsv"
    gap_config = root / "config/hx308_v02_network_gap_decisions.tsv"
    perox_config = root / "config/hx308_v02_peroxisomal_beta_oxidation.tsv"

    public_rows = validate_public_reference_evidence(root, read_tsv(public_config))
    gene_rows = build_gene_decisions(root, model, read_tsv(gene_config))
    reaction_rows = build_reaction_decisions(root, model, read_tsv(reaction_config))
    gap_rows = read_tsv(gap_config)
    perox_metabolites, perox_reactions = build_peroxisomal_design(
        model, read_tsv(perox_config)
    )
    blueprint_rows = build_blueprint_adjudications(root, gap_rows, perox_reactions)

    outputs: dict[str, tuple[Sequence[str], list[dict[str, str]]]] = {
        "public_reference_alignments.tsv": (PUBLIC_REFERENCE_FIELDS, public_rows),
        "gene_reaction_corrections.tsv": (GENE_DECISION_FIELDS, gene_rows),
        "reaction_chemistry_adjudications.tsv": (REACTION_DECISION_FIELDS, reaction_rows),
        "peroxisomal_beta_oxidation_metabolites.tsv": (PEROX_METABOLITE_FIELDS, perox_metabolites),
        "peroxisomal_beta_oxidation_reactions.tsv": (PEROX_REACTION_FIELDS, perox_reactions),
        "network_gap_registry.tsv": (tuple(gap_rows[0]), gap_rows),
        "blueprint_gate_adjudications.tsv": (BLUEPRINT_ADJUDICATION_FIELDS, blueprint_rows),
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, (fields, rows) in outputs.items():
        write_tsv(output_dir / name, fields, rows)
    write_json(output_dir / "network_curation_schema.json", _schema(outputs))

    readme = f"""# iHX308 v0.2 network-curation checkpoint

This bundle resolves the first targeted Step 7--9 cases before any three-layer
model is written. It validates {len(public_rows)} public-reference alignments,
records {len(gene_rows)} gene--reaction corrections, adjudicates
{len(reaction_rows)} existing reactions, and defines a balanced 30-reaction
C16-to-acetyl-CoA peroxisomal beta-oxidation design.

The key correction is explicit: A8249 is listerin, not a membrane desaturase.
A7740 is a candidate for C16 delta-9 activity based on a high-identity, full-length
match to functionally verified T66Des9, but that evidence is not extrapolated
to C18 delta-9 or omega-6 activity. AUR0732 is reversed for PSS2 synthesis and
restricted to the ER multipass PSS-family candidate A6271. Both corrected GPRs
remain formally incomplete, localization-conflicted, zero-bound candidates.
The canonical C18 delta-9 chemistry is retained closed because no
substrate-specific HX308 GPR has been established.

The peroxisomal design has explicit entry, activation, seven complete
oxidation/hydration/dehydrogenation/thiolysis rounds, no shortcut, no sink, and
mass/charge-balanced formulas. Its transport entry is an explicit orphan
mechanism supported by a close-strain model plus an independent oleaginous
yeast model; no transporter gene is fabricated. Balanced chemistry and a
non-empty candidate GPR never imply GPR acceptance. All 30 new reactions are
`Candidate + inactive_retained`: formal gene/reaction scores, chain-specific
substrate adjudication, the transport orphan rule, and model-level network
safety remain open before any canonical activation. Their executable bounds
are fixed at `0,0`; `design_direction=forward_irreversible` records chemistry
orientation without opening model flux.

No HX308 sequence string or licensed software asset is present in this bundle.
Only local sequence hashes and public-reference identifiers/derived alignment
metrics are frozen.

Rebuild with:

```bash
python scripts/build_hx308_v02_network_curation.py
```
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")

    artifacts = {
        path.name: {"sha256": sha256(path), "bytes": path.stat().st_size}
        for path in sorted(output_dir.iterdir())
        if path.name != "network_curation_manifest.json"
    }
    input_paths = [
        full_path, public_config, gene_config, reaction_config, gap_config, perox_config,
        root / "reports/hx308-v02-localization/localization_consensus.tsv",
        root / "reports/hx308-v02-localization/localization_manifest.json",
        root / "reports/hx308-v02-blueprint-crosswalk/lipid_pathway_blueprint.tsv",
        root / "reports/hx308-v02-blueprint-crosswalk/terpenoid_pathway_blueprint.tsv",
        root / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv",
        root / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv",
    ]
    manifest: dict[str, object] = {
        "schema_version": "1.0.0",
        "freeze_date": FREEZE_DATE,
        "qa_status": "PASS_WITH_DECLARED_NETWORK_EVIDENCE_GAPS",
        "build_command": "python scripts/build_hx308_v02_network_curation.py",
        "counts": {
            "public_reference_evidence": len(public_rows),
            "gene_reaction_corrections": len(gene_rows),
            "reaction_adjudications": len(reaction_rows),
            "peroxisomal_metabolites": len(perox_metabolites),
            "peroxisomal_reactions": len(perox_reactions),
            "peroxisomal_balanced_reactions": sum(row["mass_balance"] == "balanced" for row in perox_reactions),
            "blueprint_steps": len(blueprint_rows),
            "gap_statuses": dict(sorted(Counter(row["adjudication_status"] for row in gap_rows).items())),
        },
        "claims": {
            "a8249_is_delta9_desaturase": False,
            "a7740_supports_c16_delta9": True,
            "a7740_supports_c18_delta9": False,
            "a7740_aur1176_gpr_gate_completed": False,
            "a6271_aur0732_gpr_gate_completed": False,
            "corrected_existing_reactions_active": False,
            "c18_delta9_candidate_active": False,
            "peroxisomal_transport_gene_fabricated": False,
            "peroxisomal_chemistry_design_balanced": True,
            "peroxisomal_gpr_gate_completed": False,
            "peroxisomal_reactions_active": False,
            "network_safety_completed": False,
            "hx308_sequence_strings_in_bundle": False,
        },
        "inputs": {str(path.relative_to(root)): sha256(path) for path in input_paths},
        "artifacts": artifacts,
        "environment": {
            "python": platform.python_version(),
            "cobra": importlib.metadata.version("cobra"),
            "libsbml": importlib.metadata.version("python-libsbml"),
            "cuda_required": False,
        },
    }
    write_json(output_dir / "network_curation_manifest.json", manifest)
    return manifest
