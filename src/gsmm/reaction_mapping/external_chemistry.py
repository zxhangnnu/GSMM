"""Conservative chemistry selection for KEGG-linked reactions outside templates."""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path

from gsmm.reaction_mapping.resources import load_modelseed_reactions


ELEMENTS = {
    "H", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I", "B", "Si", "Se",
    "Na", "K", "Mg", "Ca", "Fe", "Co", "Ni", "Cu", "Zn", "Mn", "Mo", "W",
}
FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*(?:\.\d+)?)")
AUDIT_FIELDS = (
    "kegg_reaction_id", "gene_ids", "ko_ids", "gene_count", "ko_count",
    "rhea_master_ids", "modelseed_candidate_ids", "selected_modelseed_reaction_id",
    "selected_modelseed_name", "selected_stoichiometry", "selected_reversibility",
    "compound_ids", "mass_balance_status", "charge_balance_status",
    "generic_or_missing_compound_ids", "template_overlap", "chemistry_state", "reason",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_modelseed_compounds(paths: list[Path]) -> dict[str, dict[str, str]]:
    compounds: dict[str, dict[str, str]] = {}
    for path in paths:
        for row in read_tsv(path):
            identifier = row["id"]
            if identifier in compounds:
                raise ValueError(f"Duplicate ModelSEED compound {identifier}")
            compounds[identifier] = row
    return compounds


def parse_formula(formula: str) -> dict[str, float] | None:
    if not formula or formula.lower() in {"null", "none"}:
        return None
    matches = list(FORMULA_TOKEN.finditer(formula))
    if not matches or "".join(match.group(0) for match in matches) != formula:
        return None
    parsed: dict[str, float] = defaultdict(float)
    for match in matches:
        element = match.group(1)
        if element not in ELEMENTS:
            return None
        parsed[element] += float(match.group(2) or 1)
    return dict(parsed)


def parse_stoichiometry(value: str) -> list[tuple[float, str]]:
    result = []
    for item in value.split(";"):
        if not item:
            continue
        parts = item.split(":", 3)
        if len(parts) < 3:
            raise ValueError(f"Invalid ModelSEED stoichiometry item: {item}")
        result.append((float(parts[0]), parts[1]))
    if not result:
        raise ValueError("Empty ModelSEED stoichiometry")
    return result


def balance_reaction(
    reaction: dict[str, str],
    compounds: dict[str, dict[str, str]],
) -> tuple[str, str, list[str]]:
    element_balance: dict[str, float] = defaultdict(float)
    charge_balance = 0.0
    unresolved: set[str] = set()
    for coefficient, compound_id in parse_stoichiometry(reaction["stoichiometry"]):
        compound = compounds.get(compound_id)
        if not compound:
            unresolved.add(compound_id)
            continue
        formula = parse_formula(compound.get("formula", ""))
        try:
            charge = float(compound.get("charge", ""))
        except ValueError:
            charge = float("nan")
        if formula is None or charge != charge:
            unresolved.add(compound_id)
            continue
        for element, count in formula.items():
            element_balance[element] += coefficient * count
        charge_balance += coefficient * charge
    if unresolved:
        return "unresolved", "unresolved", sorted(unresolved)
    mass_ok = all(abs(value) < 1e-7 for value in element_balance.values())
    charge_ok = abs(charge_balance) < 1e-7
    return "balanced" if mass_ok else "unbalanced", "balanced" if charge_ok else "unbalanced", []


def _primary_candidate_score(row: dict[str, str], mass: str, charge: str, generic: list[str]) -> tuple[int, ...]:
    return (
        int(mass == "balanced" and charge == "balanced"),
        int(not generic),
        int(row.get("status") == "OK"),
        int(row.get("is_obsolete") == "0"),
        int(row.get("source") == "Primary Database"),
        int(row.get("abbreviation", "").startswith("R")),
        int(row.get("is_transport") == "0"),
    )


def select_modelseed_candidate(
    candidates: list[dict[str, str]],
    compounds: dict[str, dict[str, str]],
) -> tuple[dict[str, str] | None, str, str, list[str], str]:
    evaluated = []
    for row in candidates:
        try:
            mass, charge, generic = balance_reaction(row, compounds)
        except (ValueError, KeyError):
            mass, charge, generic = "unresolved", "unresolved", ["stoichiometry_parse_error"]
        evaluated.append((_primary_candidate_score(row, mass, charge, generic), row, mass, charge, generic))
    if not evaluated:
        return None, "unresolved", "unresolved", [], "no_ModelSEED_cross_reference"
    evaluated.sort(key=lambda item: (item[0], item[1]["id"]), reverse=True)
    best_score = evaluated[0][0]
    best = [item for item in evaluated if item[0] == best_score]
    stoichiometries = {item[1]["stoichiometry"] for item in best}
    if len(stoichiometries) > 1:
        return None, "unresolved", "unresolved", [], "multiple_equally_ranked_nonidentical_chemistries"
    _, row, mass, charge, generic = sorted(best, key=lambda item: item[1]["id"])[0]
    if mass != "balanced" or charge != "balanced" or generic:
        return row, mass, charge, generic, "selected_for_audit_but_not_model_ready"
    if row.get("status") != "OK" or row.get("is_obsolete") != "0":
        return row, mass, charge, generic, "selected_noncurrent_ModelSEED_record_not_model_ready"
    return row, mass, charge, generic, "balanced_unique_or_stoichiometrically_identical_ModelSEED_chemistry"


def audit_external_kegg_chemistry(
    full_kegg_mapping: Path,
    template_ledger: Path,
    reaction_evidence_path: Path,
    reaction_paths: list[Path],
    compound_paths: list[Path],
) -> list[dict[str, str]]:
    mappings = read_tsv(full_kegg_mapping)
    template_rows = read_tsv(template_ledger)
    template_kegg = {
        identifier for row in template_rows
        for identifier in row["kegg_reaction_ids"].split(";") if identifier
    }
    by_kegg: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in mappings:
        for identifier in row["reaction_ids"].split(";"):
            if identifier:
                by_kegg[identifier].append(row)
    reaction_index = load_modelseed_reactions(reaction_paths)["KEGG"]
    compounds = load_modelseed_compounds(compound_paths)
    rhea_by_kegg: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(reaction_evidence_path):
        identifier = row.get("kegg_reaction_id", "")
        if identifier:
            rhea_by_kegg[identifier].update(
                item for item in row.get("rhea_master_ids", "").split(";") if item
            )
    rows = []
    for identifier, evidence in sorted(by_kegg.items()):
        if identifier in template_kegg:
            continue
        selected, mass, charge, generic, reason = select_modelseed_candidate(
            reaction_index.get(identifier, []), compounds
        )
        rhea = sorted(rhea_by_kegg.get(identifier, set()))
        candidates = reaction_index.get(identifier, [])
        if selected is not None and reason.startswith("balanced_unique"):
            chemistry_state = "A_balanced_database_chemistry_candidate"
        elif rhea:
            chemistry_state = "B_Rhea_curated_requires_compound_crosswalk"
        else:
            chemistry_state = "C_chemistry_unresolved"
        rows.append({
            "kegg_reaction_id": identifier,
            "gene_ids": ";".join(sorted({row["gene_id"] for row in evidence})),
            "ko_ids": ";".join(sorted({row["ko_id"] for row in evidence})),
            "gene_count": str(len({row["gene_id"] for row in evidence})),
            "ko_count": str(len({row["ko_id"] for row in evidence})),
            "rhea_master_ids": ";".join(rhea),
            "modelseed_candidate_ids": ";".join(sorted({row["id"] for row in candidates})),
            "selected_modelseed_reaction_id": selected["id"] if selected else "",
            "selected_modelseed_name": selected.get("name", "") if selected else "",
            "selected_stoichiometry": selected.get("stoichiometry", "") if selected else "",
            "selected_reversibility": selected.get("reversibility", "") if selected else "",
            "compound_ids": selected.get("compound_ids", "") if selected else "",
            "mass_balance_status": mass,
            "charge_balance_status": charge,
            "generic_or_missing_compound_ids": ";".join(generic),
            "template_overlap": "false",
            "chemistry_state": chemistry_state,
            "reason": reason,
        })
    return rows


def write_audit(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=AUDIT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
