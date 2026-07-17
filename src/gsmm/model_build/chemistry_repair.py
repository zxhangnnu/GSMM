"""Conservative repair of zero-bound Stage-1 reaction chemistry.

This module separates chemical identity repair from reaction activation.  A
database equation may replace a disabled template equation only when every
template and model participant has a unique ModelSEED identity and the exact
non-proton/non-water stoichiometry agrees.  Activation is a later gate: the
default result keeps repaired reactions at zero bounds until energy-cycle and
metabolic-task validation is supplied explicitly.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from gsmm.model_build.multireference_union import canonical_gpr
from gsmm.reaction_mapping.chemistry import (
    DEFAULT_PROTON_WATER_IDS,
    ModelSeedCompoundAliasIndex,
    StoichiometricTerm,
    build_modelseed_compound_alias_index,
    canonical_compartment_signature,
    match_core_stoichiometry,
    parse_template_chemistry_signature,
    stoichiometric_terms,
)
from gsmm.reaction_mapping.external_chemistry import parse_formula, parse_stoichiometry


# These nine audit hits are an allowlist for exact re-evaluation, not a claim
# that all nine can be materialized with the currently pinned resources.
STRICT_CHEMISTRY_REPAIR_CANDIDATES = frozenset({
    "ACALD", "ATDTM", "DNK", "GALK", "SAT", "SLI0300", "SLI0301",
    "UGLT", "UMPK",
})
STRICT_REACTIVATION_CANDIDATES = frozenset({
    "ACALD", "ATDTM", "GALK", "SLI0300", "SLI0301", "UMPK",
})
SAFE_GPR_REVIEW_STATES = frozenset({
    "draft_complete_curated", "draft_complete_confidence2",
})
DECISION_FIELDS = (
    "decision_id", "reaction_id", "reaction_class", "source_model",
    "source_reaction_id", "reaction_cluster_id", "original_bounds",
    "final_bounds", "before_equation", "after_equation",
    "before_mass_balance", "before_charge_balance", "after_mass_balance",
    "after_charge_balance", "before_missing_formula_metabolites",
    "after_missing_formula_metabolites",
    "template_chemistry_signature", "candidate_route", "candidate_database_ids",
    "chemistry_source", "chemistry_version", "participant_mapping",
    "direction_prior", "recommended_bounds", "compartment_gate",
    "duplicate_gate", "gpr_gate", "proposed_gpr",
    "pfa_pks_gate", "incomplete_complex_gate", "chemistry_decision",
    "reactivation_decision", "simulation_active", "reason_codes",
)


@dataclass(frozen=True)
class ChemistryCandidate:
    route: str
    database_ids: tuple[str, ...]
    source: str
    version: str
    terms: tuple[StoichiometricTerm, ...]
    direction_prior: str
    template_mapping: Mapping[str, str]
    model_mapping: Mapping[str, str]


@dataclass(frozen=True)
class ChemistryRepairResult:
    full_genre: Any
    simulation_ready: Any
    decisions: tuple[dict[str, str], ...]
    summary: Mapping[str, Any]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [
            {key: (value or "").strip() for key, value in row.items()}
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def split_values(value: object) -> list[str]:
    if value is None:
        return []
    if isinstance(value, (list, tuple, set, frozenset)):
        return sorted({str(item).strip() for item in value if str(item).strip()})
    return sorted({item.strip() for item in str(value).replace(",", ";").split(";") if item.strip()})


def _aliases(value: str, namespace: str) -> set[str]:
    match = re.search(
        rf"(?:^|\|){re.escape(namespace)}:\s*([^|]+)", value or "", flags=re.I
    )
    if not match:
        return set()
    return {item.strip() for item in match.group(1).split(";") if item.strip()}


def _reaction_alias_index(
    rows: Iterable[Mapping[str, str]], namespace: str,
) -> dict[str, tuple[Mapping[str, str], ...]]:
    index: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in rows:
        if row.get("status") != "OK" or row.get("is_obsolete") != "0":
            continue
        for identifier in _aliases(str(row.get("aliases", "")), namespace):
            index[identifier].append(row)
    return {key: tuple(value) for key, value in index.items()}


def _template_term_namespace(identifier: str) -> tuple[str, str]:
    if re.fullmatch(r"C\d{5}", identifier, flags=re.I):
        return "kegg", identifier.upper()
    if re.fullmatch(r"(?:CHEBI:)?\d+", identifier, flags=re.I):
        return "chebi", identifier
    return "bigg", identifier


def _map_template_terms(
    signature: str,
    alias_index: ModelSeedCompoundAliasIndex,
) -> tuple[tuple[StoichiometricTerm, ...] | None, dict[str, str], list[str]]:
    parsed = parse_template_chemistry_signature(signature)
    mapped: list[StoichiometricTerm] = []
    mapping: dict[str, str] = {}
    problems: list[str] = []
    for term in parsed:
        namespace, identifier = _template_term_namespace(term.compound_id)
        matches = alias_index.lookup(namespace, identifier)
        if len(matches) != 1:
            state = "missing" if not matches else "ambiguous"
            problems.append(f"template_{state}_{namespace}:{term.compound_id}")
            continue
        compound_id = next(iter(matches))
        mapping[term.compound_id] = compound_id
        mapped.append(StoichiometricTerm(term.coefficient, compound_id, term.compartment))
    return (stoichiometric_terms(mapped) if not problems else None), mapping, problems


def _annotation_seed_candidates(
    metabolite: Any,
    alias_index: ModelSeedCompoundAliasIndex,
) -> set[str]:
    direct = set(split_values(metabolite.annotation.get("seed.compound")))
    if len(direct) == 1:
        return direct
    candidates: set[str] = set(direct)
    for namespace, key in (
        ("kegg", "kegg.compound"), ("chebi", "chebi"),
        ("bigg", "bigg.metabolite"),
    ):
        for identifier in split_values(metabolite.annotation.get(key)):
            candidates.update(alias_index.lookup(namespace, identifier))
    base = metabolite.id.split("[", 1)[0]
    if base.startswith("ms_cpd"):
        candidates.add(base.removeprefix("ms_"))
    for prefix in ("ics_", "icy_"):
        if base.startswith(prefix):
            base = base.removeprefix(prefix)
            break
    candidates.update(alias_index.lookup("bigg", base))
    return candidates


def _map_model_terms(
    reaction: Any,
    alias_index: ModelSeedCompoundAliasIndex,
) -> tuple[tuple[StoichiometricTerm, ...] | None, dict[str, str], list[str]]:
    terms: list[StoichiometricTerm] = []
    mapping: dict[str, str] = {}
    problems: list[str] = []
    for metabolite, coefficient in reaction.metabolites.items():
        matches = _annotation_seed_candidates(metabolite, alias_index)
        if len(matches) != 1:
            state = "missing" if not matches else "ambiguous"
            problems.append(f"model_{state}_compound:{metabolite.id}")
            continue
        compound_id = next(iter(matches))
        mapping[metabolite.id] = compound_id
        terms.append(StoichiometricTerm(
            Fraction(str(coefficient)), compound_id, metabolite.compartment or "",
        ))
    return (stoichiometric_terms(terms) if not problems else None), mapping, problems


def _modelseed_terms(row: Mapping[str, str]) -> tuple[StoichiometricTerm, ...]:
    return stoichiometric_terms(
        (Fraction(str(coefficient)), compound_id)
        for coefficient, compound_id in parse_stoichiometry(str(row["stoichiometry"]))
    )


RHEA_TERM = re.compile(r"(?:(\d+(?:\.\d+)?)\s+)?CHEBI:(\d+)")


def _rhea_terms(
    equation: str,
    alias_index: ModelSeedCompoundAliasIndex,
) -> tuple[tuple[StoichiometricTerm, ...] | None, dict[str, str], list[str]]:
    sides = equation.split(" = ")
    if len(sides) != 2:
        return None, {}, ["rhea_master_equation_not_equals_form"]
    terms: list[StoichiometricTerm] = []
    mapping: dict[str, str] = {}
    problems: list[str] = []
    for sign, side in ((-1, sides[0]), (1, sides[1])):
        for token in side.split(" + "):
            match = RHEA_TERM.fullmatch(token.strip())
            if not match:
                problems.append(f"rhea_unparseable_participant:{token.strip()}")
                continue
            coefficient, chebi = match.groups()
            identifier = f"CHEBI:{chebi}"
            matches = alias_index.lookup("chebi", identifier)
            if len(matches) != 1:
                state = "missing" if not matches else "ambiguous"
                problems.append(f"rhea_{state}_chebi:{identifier}")
                continue
            compound_id = next(iter(matches))
            mapping[identifier] = compound_id
            terms.append(StoichiometricTerm(
                Fraction(sign) * Fraction(coefficient or "1"), compound_id, "",
            ))
    return (stoichiometric_terms(terms) if not problems else None), mapping, problems


def _core_orientation_scale(
    reference: Sequence[StoichiometricTerm],
    candidate: Sequence[StoichiometricTerm],
) -> Fraction:
    ignored = DEFAULT_PROTON_WATER_IDS
    ref = {term.compound_id: term.coefficient for term in reference if term.compound_id not in ignored}
    cand = {term.compound_id: term.coefficient for term in candidate if term.compound_id not in ignored}
    common = sorted(set(ref) & set(cand))
    if not common:
        raise ValueError("Cannot orient an equation without a shared core participant")
    scale = ref[common[0]] / cand[common[0]]
    if not all(ref[key] == cand[key] * scale for key in common):
        raise ValueError("Core equation coefficients do not share one orientation/scale")
    return scale


def _candidate_balance(
    terms: Sequence[StoichiometricTerm],
    compounds: Mapping[str, Mapping[str, str]],
) -> tuple[str, str, dict[str, str]]:
    elements: dict[str, Fraction] = defaultdict(Fraction)
    charge = Fraction()
    unresolved: dict[str, str] = {}
    for term in terms:
        row = compounds.get(term.compound_id)
        if row is None:
            unresolved[term.compound_id] = "compound_missing"
            continue
        formula_text = str(row.get("formula", ""))
        formula = parse_formula(formula_text)
        try:
            raw_charge = Fraction(str(row.get("charge", "")))
        except (ValueError, ZeroDivisionError):
            raw_charge = None
        if formula is None or "." in formula_text or raw_charge is None:
            unresolved[term.compound_id] = "formula_or_charge_unresolved"
            continue
        for element, count in formula.items():
            elements[element] += term.coefficient * Fraction(str(count))
        charge += term.coefficient * raw_charge
    if unresolved:
        return "unresolved", "unresolved", unresolved
    mass_imbalance = {key: str(value) for key, value in elements.items() if value}
    charge_imbalance = {} if not charge else {"charge": str(charge)}
    return (
        "balanced" if not mass_imbalance else "unbalanced",
        "balanced" if not charge_imbalance else "unbalanced",
        {**mass_imbalance, **charge_imbalance},
    )


def _select_candidate(
    reaction: Any,
    template: Mapping[str, str],
    *,
    alias_index: ModelSeedCompoundAliasIndex,
    modelseed_reactions_by_bigg: Mapping[str, Sequence[Mapping[str, str]]],
    rhea_master_by_ec: Mapping[str, set[str]],
    rhea_records: Mapping[str, Mapping[str, str]],
    compounds: Mapping[str, Mapping[str, str]],
    modelseed_version: str,
    rhea_version: str,
) -> tuple[ChemistryCandidate | None, list[str]]:
    template_terms, template_mapping, problems = _map_template_terms(
        template.get("chemistry_signature", ""), alias_index
    )
    model_terms, model_mapping, model_problems = _map_model_terms(reaction, alias_index)
    problems.extend(model_problems)
    if template_terms is None or model_terms is None:
        return None, problems

    # A reference reaction ID is accepted as a BiGG alias only by exact,
    # case-sensitive lookup. Explicit BiGG xrefs are considered as well.
    bigg_ids = set(split_values(template.get("bigg_reaction_ids")))
    bigg_ids.add(str(template.get("template_reaction_id", "")))
    modelseed_rows = {
        str(row["id"]): row
        for identifier in sorted(bigg_ids)
        for row in modelseed_reactions_by_bigg.get(identifier, ())
    }
    if len(modelseed_rows) == 1:
        row = next(iter(modelseed_rows.values()))
        try:
            candidate_terms = _modelseed_terms(row)
        except (KeyError, ValueError) as error:
            problems.append(f"modelseed_stoichiometry_error:{type(error).__name__}")
        else:
            template_match = match_core_stoichiometry(template_terms, candidate_terms)
            model_match = match_core_stoichiometry(model_terms, candidate_terms)
            mass, charge, imbalance = _candidate_balance(candidate_terms, compounds)
            if template_match.exact and model_match.exact and mass == charge == "balanced":
                scale = _core_orientation_scale(model_terms, candidate_terms)
                aligned = tuple(
                    StoichiometricTerm(term.coefficient * scale, term.compound_id, "")
                    for term in candidate_terms
                )
                return ChemistryCandidate(
                    route=(
                        "exact_BiGG_reaction_alias_core_parity_"
                        "full_candidate_retained"
                    ),
                    database_ids=(str(row["id"]),),
                    source="ModelSEED", version=modelseed_version, terms=aligned,
                    direction_prior=str(row.get("reversibility", "")),
                    template_mapping=template_mapping, model_mapping=model_mapping,
                ), problems
            problems.append(
                "modelseed_full_parity_or_balance_failed:"
                f"template={template_match.exact};model={model_match.exact};"
                f"mass={mass};charge={charge};imbalance={json.dumps(imbalance, sort_keys=True)}"
            )
    elif len(modelseed_rows) > 1:
        problems.append("ambiguous_exact_BiGG_reaction_alias")

    ec_numbers = [
        value for value in split_values(template.get("ec_numbers"))
        if value and "-" not in value
    ]
    masters = {
        master for ec in ec_numbers for master in rhea_master_by_ec.get(ec, set())
    }
    if len(masters) != 1:
        problems.append("missing_unique_Rhea_master" if not masters else "ambiguous_Rhea_master")
        return None, problems
    master = next(iter(masters))
    record = rhea_records.get(master)
    if not record:
        problems.append(f"Rhea_master_record_missing:{master}")
        return None, problems
    candidate_terms, _rhea_mapping, rhea_problems = _rhea_terms(
        str(record.get("EQUATION", "")), alias_index
    )
    problems.extend(rhea_problems)
    if candidate_terms is None:
        return None, problems
    template_match = match_core_stoichiometry(template_terms, candidate_terms)
    model_match = match_core_stoichiometry(model_terms, candidate_terms)
    mass, charge, imbalance = _candidate_balance(candidate_terms, compounds)
    if not template_match.exact or not model_match.exact or mass != "balanced" or charge != "balanced":
        problems.append(
            "rhea_full_parity_or_balance_failed:"
            f"template={template_match.exact};model={model_match.exact};"
            f"mass={mass};charge={charge};imbalance={json.dumps(imbalance, sort_keys=True)}"
        )
        return None, problems
    scale = _core_orientation_scale(model_terms, candidate_terms)
    aligned = tuple(
        StoichiometricTerm(term.coefficient * scale, term.compound_id, "")
        for term in candidate_terms
    )
    return ChemistryCandidate(
        route="unique_Rhea_master_core_parity_full_candidate_retained",
        database_ids=(master,), source="Rhea", version=rhea_version,
        terms=aligned, direction_prior="Rhea_master_undirected",
        template_mapping=template_mapping, model_mapping=model_mapping,
    ), problems


def _reaction_class(reaction: Any) -> str:
    if reaction.boundary:
        return "boundary"
    return "transport" if len(reaction.compartments) > 1 else "internal"


def _balance_text(reaction: Any) -> tuple[str, str]:
    balance = reaction.check_mass_balance()
    mass = {key: value for key, value in balance.items() if key != "charge"}
    charge = balance.get("charge", 0)
    return (
        "balanced" if not mass else json.dumps(mass, sort_keys=True),
        "balanced" if not charge else str(charge),
    )


def _proposed_gpr(
    reaction_id: str,
    rows_by_reaction: Mapping[str, Sequence[Mapping[str, str]]],
) -> tuple[str, bool, bool]:
    rows = rows_by_reaction.get(reaction_id, ())
    pfa = any("Pfa_PKS_granularity" in str(row.get("gpr_status", "")) for row in rows)
    incomplete = any(
        "incomplete" in (
            f"{row.get('gpr_status', '')};{row.get('review_status', '')}"
        ).lower()
        for row in rows
    )
    # Only complete template Boolean systems may become a formal GPR. Rows
    # such as ``draft_confidence2_no_template_boolean_rule`` remain useful
    # candidates, but OR-ing them into a complete complex would weaken the
    # required AND logic (A or (A and B) collapses to A).
    complete_rows = [
        row for row in rows
        if str(row.get("review_status", "")) in SAFE_GPR_REVIEW_STATES
    ]
    rules = sorted({
        canonical_gpr(str(row.get("proposed_gpr", "")))
        for row in complete_rows if str(row.get("proposed_gpr", "")).strip()
    })
    if not rules:
        return "", pfa, incomplete
    combined = " or ".join(
        f"({rule})" if " and " in f" {rule} " else rule for rule in rules
    )
    return canonical_gpr(combined), pfa, incomplete


def _active_standard_signatures(
    model: Any,
    alias_index: ModelSeedCompoundAliasIndex,
) -> dict[tuple[tuple[str, str, Fraction], ...], set[str]]:
    signatures: dict[tuple[tuple[str, str, Fraction], ...], set[str]] = defaultdict(set)
    for reaction in model.reactions:
        if str(reaction.annotation.get("hx308.simulation_active", "true")).lower() != "true":
            continue
        terms, _mapping, problems = _map_model_terms(reaction, alias_index)
        if terms is None or problems or reaction.boundary:
            continue
        signatures[canonical_compartment_signature(terms)].add(reaction.id)
    return signatures


def _candidate_signature(candidate: ChemistryCandidate, compartment: str) -> tuple:
    return canonical_compartment_signature(
        StoichiometricTerm(term.coefficient, term.compound_id, compartment)
        for term in candidate.terms
    )


def _replace_chemistry(
    reaction: Any,
    candidate: ChemistryCandidate,
    compounds: Mapping[str, Mapping[str, str]],
    compartment: str,
) -> None:
    from cobra import Metabolite

    model = reaction.model
    mapped: dict[Any, float] = defaultdict(float)
    for term in candidate.terms:
        compound = compounds[term.compound_id]
        identifier = f"ms_{term.compound_id}[{compartment}]"
        if identifier in model.metabolites:
            metabolite = model.metabolites.get_by_id(identifier)
            if metabolite.formula != compound.get("formula") or metabolite.charge != int(float(compound["charge"])):
                raise ValueError(f"Existing standardized metabolite conflicts: {identifier}")
        else:
            metabolite = Metabolite(
                identifier, name=compound.get("name") or term.compound_id,
                formula=compound.get("formula") or None,
                charge=int(float(compound["charge"])), compartment=compartment,
            )
            metabolite.annotation["seed.compound"] = term.compound_id
            metabolite.annotation["hx308.chemistry_identity_source"] = candidate.source
        mapped[metabolite] += float(term.coefficient)
    reaction.subtract_metabolites(dict(reaction.metabolites))
    reaction.add_metabolites(dict(mapped))


def build_chemistry_repair(
    model: Any,
    *,
    template_rows: Sequence[Mapping[str, str]],
    reconstruction_ledger_rows: Sequence[Mapping[str, str]],
    modelseed_reaction_rows: Sequence[Mapping[str, str]],
    modelseed_compound_rows: Sequence[Mapping[str, str]],
    rhea_records: Mapping[str, Mapping[str, str]],
    rhea2ec_rows: Sequence[Mapping[str, str]],
    modelseed_version: str = "v1.1.2",
    rhea_version: str = "141",
    eligible_reaction_ids: Iterable[str] = STRICT_CHEMISTRY_REPAIR_CANDIDATES,
    reactivation_candidate_ids: Iterable[str] = STRICT_REACTIVATION_CANDIDATES,
    validated_reactivation_ids: Iterable[str] = (),
) -> ChemistryRepairResult:
    """Repair exact chemistry and emit a distinct disabled-free simulation copy.

    ``validated_reactivation_ids`` must be supplied only by a caller that has
    already completed direction, energy-cycle and metabolic-task validation.
    The default therefore repairs chemistry but restores no bounds.
    """
    full = model.copy()
    simulation_model_id = full.id
    simulation_model_name = full.name
    disabled = sorted(
        (
            reaction for reaction in full.reactions
            if str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false"
        ),
        key=lambda item: item.id,
    )
    eligible = frozenset(eligible_reaction_ids)
    reactivation_candidates = frozenset(reactivation_candidate_ids)
    validated = frozenset(validated_reactivation_ids)
    if not validated <= reactivation_candidates:
        raise ValueError(
            "Validated reactivation IDs exceed the audited safe candidate set: "
            f"{sorted(validated - reactivation_candidates)}"
        )

    compounds = {str(row["id"]): dict(row) for row in modelseed_compound_rows}
    if len(compounds) != len(modelseed_compound_rows):
        raise ValueError("Duplicate ModelSEED compound rows")
    alias_index = build_modelseed_compound_alias_index(modelseed_compound_rows)
    reactions_by_bigg = _reaction_alias_index(modelseed_reaction_rows, "BiGG")
    rhea_by_ec: dict[str, set[str]] = defaultdict(set)
    for row in rhea2ec_rows:
        ec = str(row.get("ID", ""))
        master = str(row.get("MASTER_ID", ""))
        if ec and master:
            rhea_by_ec[ec].add(master)
    templates_by_member = {
        (str(row.get("template_model", "")), str(row.get("template_reaction_id", ""))): row
        for row in template_rows
    }
    templates_by_cluster: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in template_rows:
        templates_by_cluster[str(row.get("reaction_cluster_id", ""))].append(row)
    ledger_by_reaction: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in reconstruction_ledger_rows:
        if row.get("model_reaction_id"):
            ledger_by_reaction[str(row["model_reaction_id"])].append(row)
    active_signatures = _active_standard_signatures(full, alias_index)

    decisions: list[dict[str, str]] = []
    repaired_ids: set[str] = set()
    pending_ids: set[str] = set()
    activated_ids: set[str] = set()
    for index, reaction in enumerate(disabled, start=1):
        before_equation = reaction.reaction
        before_mass, before_charge = _balance_text(reaction)
        before_missing_formula = ";".join(sorted(
            metabolite.id for metabolite in reaction.metabolites if not metabolite.formula
        ))
        source_model = str(reaction.annotation.get("hx308.union_source_model", ""))
        source_id = str(reaction.annotation.get("hx308.union_source_reaction_id", reaction.id))
        cluster_id = str(reaction.annotation.get("hx308.union_cluster_id", ""))
        template = templates_by_member.get((source_model, source_id))
        if template is None and len(templates_by_cluster.get(cluster_id, ())) == 1:
            template = templates_by_cluster[cluster_id][0]
        original_bounds = reaction.bounds
        reasons: list[str] = []
        candidate: ChemistryCandidate | None = None
        if reaction.id not in eligible:
            reasons.append("outside_strict_stage1_1_candidate_allowlist")
        elif template is None:
            reasons.append("no_unique_source_template_row")
        else:
            candidate, candidate_reasons = _select_candidate(
                reaction, template, alias_index=alias_index,
                modelseed_reactions_by_bigg=reactions_by_bigg,
                rhea_master_by_ec=rhea_by_ec, rhea_records=rhea_records,
                compounds=compounds, modelseed_version=modelseed_version,
                rhea_version=rhea_version,
            )
            reasons.extend(candidate_reasons)

        compartments = sorted(reaction.compartments)
        compartment_gate = "PASS_single_compartment" if len(compartments) == 1 else "FAIL_topology_not_uniquely_reconstructable"
        duplicate_ids: set[str] = set()
        if candidate is not None and len(compartments) == 1:
            duplicate_ids = active_signatures.get(
                _candidate_signature(candidate, compartments[0]), set()
            )
        duplicate_gate = "PASS_no_active_duplicate" if not duplicate_ids else f"FAIL_active_duplicates:{';'.join(sorted(duplicate_ids))}"
        proposed_gpr, pfa, incomplete = _proposed_gpr(reaction.id, ledger_by_reaction)
        safe_gpr = (
            reaction.id in reactivation_candidates and bool(proposed_gpr)
            and not pfa and not incomplete
        )
        gpr_gate = "PASS_complete_audited_GPR" if safe_gpr else "FAIL_not_in_safe_reactivation_set_or_GPR_incomplete"
        pfa_gate = "FAIL_Pfa_PKS_granularity_conflict" if pfa else "PASS_not_Pfa_PKS_conflict"
        complex_gate = "FAIL_incomplete_complex_logic" if incomplete else "PASS_no_incomplete_complex_logic"
        chemistry_decision = "unresolved_retained_disabled"
        reactivation_decision = "not_eligible"
        after_mass, after_charge = before_mass, before_charge
        if candidate is not None and compartment_gate.startswith("PASS") and duplicate_ids:
            chemistry_decision = "chemistry_resolved_redundant_after_standardization"
            reactivation_decision = "redundant_active_chemistry_not_reactivated"
            duplicate_gate = f"RESOLVED_redundant_with_active:{';'.join(sorted(duplicate_ids))}"
            reaction.annotation.update({
                "hx308.chemistry_status": "resolved_redundant_active_chemistry",
                "hx308.chemistry_repair_source": f"{candidate.source}_{candidate.version}",
                "hx308.chemistry_repair_route": candidate.route,
                "hx308.chemistry_repair_database_ids": list(candidate.database_ids),
                "hx308.standardized_chemistry_duplicate_of": sorted(duplicate_ids),
                "hx308.reactivation_state": "not_applicable_redundant_chemistry",
                "hx308.simulation_active": "false",
            })
            reaction.lower_bound = reaction.upper_bound = 0.0
        elif candidate is not None and compartment_gate.startswith("PASS"):
            _replace_chemistry(reaction, candidate, compounds, compartments[0])
            after_mass, after_charge = _balance_text(reaction)
            if after_mass != "balanced" or after_charge != "balanced":
                raise ValueError(
                    f"Database chemistry became unbalanced after materialization: {reaction.id}"
                )
            repaired_ids.add(reaction.id)
            chemistry_decision = "repaired_exact_database_chemistry"
            reaction.annotation.update({
                "hx308.chemistry_status": "database_chemistry_repaired_pending_validation",
                "hx308.chemistry_repair_source": f"{candidate.source}_{candidate.version}",
                "hx308.chemistry_repair_route": candidate.route,
                "hx308.chemistry_repair_database_ids": list(candidate.database_ids),
                "hx308.simulation_active": "false",
            })
            reaction.lower_bound = reaction.upper_bound = 0.0
            if safe_gpr:
                reaction.annotation["hx308.proposed_reactivation_gpr"] = proposed_gpr
                reaction.annotation["hx308.reactivation_state"] = "pending_energy_task_validation"
                pending_ids.add(reaction.id)
                reactivation_decision = "pending_direction_energy_task_validation"
            else:
                reaction.annotation["hx308.reactivation_state"] = "blocked_GPR_gate"
                reactivation_decision = "chemistry_only_GPR_blocked"
            if reaction.id in validated:
                # The source template orientation has already been preserved by
                # _core_orientation_scale. Bounds are restored only after an
                # explicit caller assertion that downstream gates passed.
                reversible = str(template.get("reversible", "")).lower() == "true"
                reaction.bounds = (-1000.0, 1000.0) if reversible else (0.0, 1000.0)
                reaction.gene_reaction_rule = proposed_gpr
                reaction.annotation["hx308.simulation_active"] = "true"
                reaction.annotation["hx308.reactivation_state"] = "validated_and_reactivated"
                pending_ids.discard(reaction.id)
                activated_ids.add(reaction.id)
                reactivation_decision = "validated_by_caller_and_bounds_restored"
        elif candidate is not None:
            reasons.append("compartment_gate_failed")

        participant_mapping = {}
        if candidate is not None:
            participant_mapping = {
                "template_to_modelseed": dict(sorted(candidate.template_mapping.items())),
                "model_to_modelseed": dict(sorted(candidate.model_mapping.items())),
            }
        if template and str(template.get("reversible", "")).lower() == "true":
            recommended_bounds = "-1000;1000"
        elif template:
            recommended_bounds = "0;1000"
        else:
            recommended_bounds = ""
        decisions.append({
            "decision_id": f"CHEM_REPAIR_{index:05d}",
            "reaction_id": reaction.id,
            "reaction_class": _reaction_class(reaction),
            "source_model": source_model,
            "source_reaction_id": source_id,
            "reaction_cluster_id": cluster_id,
            "original_bounds": f"{original_bounds[0]:g};{original_bounds[1]:g}",
            "final_bounds": f"{reaction.lower_bound:g};{reaction.upper_bound:g}",
            "before_equation": before_equation,
            "after_equation": reaction.reaction,
            "before_mass_balance": before_mass,
            "before_charge_balance": before_charge,
            "after_mass_balance": after_mass,
            "after_charge_balance": after_charge,
            "before_missing_formula_metabolites": before_missing_formula,
            "after_missing_formula_metabolites": ";".join(sorted(
                metabolite.id for metabolite in reaction.metabolites if not metabolite.formula
            )),
            "template_chemistry_signature": str(template.get("chemistry_signature", "")) if template else "",
            "candidate_route": candidate.route if candidate else "",
            "candidate_database_ids": ";".join(candidate.database_ids) if candidate else "",
            "chemistry_source": candidate.source if candidate else "",
            "chemistry_version": candidate.version if candidate else "",
            "participant_mapping": json.dumps(participant_mapping, sort_keys=True, separators=(",", ":")),
            "direction_prior": candidate.direction_prior if candidate else "",
            "recommended_bounds": recommended_bounds,
            "compartment_gate": compartment_gate,
            "duplicate_gate": duplicate_gate,
            "gpr_gate": gpr_gate,
            "proposed_gpr": proposed_gpr,
            "pfa_pks_gate": pfa_gate,
            "incomplete_complex_gate": complex_gate,
            "chemistry_decision": chemistry_decision,
            "reactivation_decision": reactivation_decision,
            "simulation_active": str(reaction.id in activated_ids).lower(),
            "reason_codes": ";".join(filter(None, reasons)),
        })

    if len(decisions) != len(disabled) or len({row["reaction_id"] for row in decisions}) != len(disabled):
        raise ValueError("Chemistry adjudication must contain exactly one row per disabled reaction")
    full.id = "iHX308_GENRE_v0_1_chemistry_repaired"
    full.name = "HX-308 full GENRE Stage 1.1 chemistry-repaired knowledgebase"
    simulation_ready = full.copy()
    simulation_ready.id = simulation_model_id
    simulation_ready.name = simulation_model_name
    still_disabled = [
        reaction for reaction in simulation_ready.reactions
        if str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false"
    ]
    simulation_ready.remove_reactions(still_disabled, remove_orphans=True)
    summary = {
        "status": "chemistry_repaired_reactivation_pending_validation",
        "input_disabled_reactions": len(disabled),
        "unique_decisions": len(decisions),
        "chemistry_repaired": len(repaired_ids),
        "chemistry_repaired_reaction_ids": sorted(repaired_ids),
        "chemistry_resolved_redundant": sum(
            row["chemistry_decision"] == "chemistry_resolved_redundant_after_standardization"
            for row in decisions
        ),
        "chemistry_resolved_redundant_reaction_ids": sorted(
            row["reaction_id"] for row in decisions
            if row["chemistry_decision"] == "chemistry_resolved_redundant_after_standardization"
        ),
        "reactivation_pending": len(pending_ids),
        "reactivation_pending_reaction_ids": sorted(pending_ids),
        "validated_and_reactivated": len(activated_ids),
        "validated_and_reactivated_reaction_ids": sorted(activated_ids),
        "still_disabled_removed_from_simulation_ready": len(still_disabled),
        "full_genre_reactions": len(full.reactions),
        "simulation_ready_reactions": len(simulation_ready.reactions),
        "decision_counts": dict(sorted(Counter(
            row["chemistry_decision"] for row in decisions
        ).items())),
        "database_versions": {"ModelSEED": modelseed_version, "Rhea": rhea_version},
        "policy": {
            "exact_reaction_alias_or_unique_Rhea_master_only": True,
            "exact_non_proton_non_water_core_parity_only": True,
            "full_database_candidate_retained_and_balance_checked": True,
            "Pfa_PKS_auto_reactivation_forbidden": True,
            "incomplete_complex_auto_reactivation_forbidden": True,
            "energy_and_task_validation_claimed": False,
        },
    }
    return ChemistryRepairResult(full, simulation_ready, tuple(decisions), summary)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_chemistry_repair_bundle(
    output_directory: Path,
    result: ChemistryRepairResult,
) -> Mapping[str, Any]:
    """Atomically replace an output bundle after all artifacts are written."""
    import cobra

    output_directory.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(
        prefix=f".{output_directory.name}.", dir=output_directory.parent
    ))
    backup = output_directory.with_name(f".{output_directory.name}.previous")
    try:
        full_xml = temporary / "iHX308-GENRE-v0.1-chemistry-repaired.xml"
        full_json = temporary / "iHX308-GENRE-v0.1-chemistry-repaired.json"
        simulation_xml = temporary / "iHX308-GEM-v0.1-chemistry-repair-simulation-ready.xml"
        simulation_json = temporary / "iHX308-GEM-v0.1-chemistry-repair-simulation-ready.json"
        cobra.io.write_sbml_model(result.full_genre, full_xml)
        cobra.io.save_json_model(result.full_genre, full_json)
        cobra.io.write_sbml_model(result.simulation_ready, simulation_xml)
        cobra.io.save_json_model(result.simulation_ready, simulation_json)
        with (temporary / "chemistry_repair_decisions.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(
                handle, fieldnames=DECISION_FIELDS, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(result.decisions)
        (temporary / "summary.json").write_text(
            json.dumps(result.summary, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        files = sorted(path for path in temporary.iterdir() if path.is_file())
        manifest = {
            "files": [
                {"path": path.name, "sha256": _sha256(path), "bytes": path.stat().st_size}
                for path in files
            ]
        }
        (temporary / "manifest.json").write_text(
            json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        if backup.exists():
            shutil.rmtree(backup)
        if output_directory.exists():
            os.replace(output_directory, backup)
        try:
            os.replace(temporary, output_directory)
        except Exception:
            if backup.exists() and not output_directory.exists():
                os.replace(backup, output_directory)
            raise
        if backup.exists():
            shutil.rmtree(backup)
        return manifest
    finally:
        if temporary.exists():
            shutil.rmtree(temporary)
