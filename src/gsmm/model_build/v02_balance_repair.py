"""Repair all MEMOTE balance defects in iHX308 v0.2 without deletion."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from decimal import Decimal
from math import isclose
from pathlib import Path
from typing import Any

from cobra.io import read_sbml_model, write_sbml_model


EXPECTED_SOURCE_SHA256 = (
    "a12fa1be096477dc36d80191ad56f3ddfb3c1e85fbaca853e3f3cd832ad9a3bd"
)
EXPECTED_COUNTS = {"reactions": 3015, "metabolites": 2576, "genes": 1648}
TARGET_REACTION_IDS = (
    "AUR0568",
    "AUR1079",
    "AUR1150",
    "AUR1161",
    "AUR2031",
    "AUR2032",
)
MEMOTE_BALANCE_REACTION_IDS = TARGET_REACTION_IDS + ("tag_te",)
TAG_POOL_METABOLITE_IDS = ("tag[c]", "tag[e]")

# AUR2031/AUR2032 define an average acyl pool from weights that sum to one.
# R in the connected pseudo-lipid formulas therefore represents the acyl
# residue C17.112H30.848 (the average fatty acid minus CO2).
AVERAGE_ACYL_RESIDUE = {"C": Decimal("17.112"), "H": Decimal("30.848")}
POOL_UNIT_SCALE = Decimal("125")
COMPOSITION_REACTION_SCALE = Decimal("1000")
COMPOSITION_POOL_COEFFICIENT_SCALE = (
    COMPOSITION_REACTION_SCALE / POOL_UNIT_SCALE
)

# This is the exact R-linked lipid component reached from t66fa/t66acylcoa
# through reactions that are balanced in v0.2. Cytochrome-b5 R placeholders
# are deliberately excluded: their R group is a heme/protein substituent, not
# an acyl residue, and cancels independently in the desaturase reactions.
LIPID_PSEUDO_METABOLITE_IDS = (
    "1lpc[c]",
    "1p1dmi34b[c]",
    "2lpe[c]",
    "acglp[c]",
    "agl3p[c]",
    "at3p2[c]",
    "cdpdg[c]",
    "cdpdg[m]",
    "cer[c]",
    "chlestr[c]",
    "clpn[c]",
    "clpn[m]",
    "d45pi[c]",
    "dacyl_2_amineth[c]",
    "dagly[c]",
    "dcer2[c]",
    "dgdg[c]",
    "glucer[c]",
    "lpc[c]",
    "lpc[e]",
    "lpe[c]",
    "magly[c]",
    "magly[e]",
    "mgdg[c]",
    "mlcl[c]",
    "nadgpis[c]",
    "pa[c]",
    "pa[e]",
    "pa[m]",
    "pail5p_cho[c]",
    "pc[c]",
    "pc[e]",
    "pcer2[c]",
    "pcpmme[c]",
    "pe[c]",
    "pe[e]",
    "pe[m]",
    "pg[c]",
    "pg[e]",
    "pg[m]",
    "pgp[c]",
    "pins4p[c]",
    "pins[c]",
    "pinsp[c]",
    "pndm[c]",
    "ps[c]",
    "ps[e]",
    "ps[m]",
    "ptpht[c]",
    "pyi35bp[c]",
    "spmylin[c]",
    "t66acylcoa[c]",
    "t66fa[c]",
    "tagly[c]",
)

REPAIR_RATIONALES = {
    "AUR0568": (
        "Keep KEGG R09845 stoichiometry; restore a computable n=2 "
        "representative of KEGG generic peptide C2H4NO2R(C2H2NOR)n."
    ),
    "AUR1079": (
        "Normalize KEGG R04313 generic polymer bookkeeping to one protein "
        "pool unit and one hydrolysis water; biochemical participants stay "
        "unchanged."
    ),
    "AUR1150": (
        "Represent the documented non-enzymatic air oxidation explicitly: "
        "tetrahydropterin + 0.5 O2 -> sepiapterin + H2O."
    ),
    "AUR1161": (
        "Correct pcsfcysme to KEGG C04748 formula C21H35N2O3SR; the methyl "
        "ester differs from C04506 by CH2."
    ),
    "AUR2031": (
        "Replace the generic acyl R group with the exact weighted mean "
        "composition of the eight registered acyl-CoA inputs."
    ),
    "AUR2032": (
        "Replace the generic fatty-acid R group with the exact weighted mean "
        "composition of the same eight registered fatty-acid outputs."
    ),
    "tag_te": (
        "Resolve the formula-indeterminate generic TAG transport by assigning "
        "both compartment copies the existing exact tagly[c] 125-molecule "
        "pool formula and charge; transport stoichiometry and bounds stay "
        "unchanged."
    ),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _counts(model: Any) -> dict[str, int]:
    return {
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
    }


def _json_balance(reaction: Any) -> str:
    return json.dumps(
        reaction.check_mass_balance(),
        ensure_ascii=False,
        sort_keys=True,
    )


def _format_count(value: Decimal) -> str:
    integral = value.to_integral_value()
    if value == integral:
        return str(integral)
    return format(value.normalize(), "f")


def replace_acyl_placeholder(formula: str) -> str:
    """Replace each R in a pseudo-lipid formula with the average acyl residue."""

    from cobra.core import Metabolite

    probe = Metabolite("_formula_probe", formula=formula)
    elements = {
        element: Decimal(str(count))
        for element, count in probe.elements.items()
    }
    r_count = elements.pop("R", Decimal("0"))
    if r_count <= 0:
        raise ValueError(f"Expected an R placeholder in formula {formula!r}")
    for element, count in AVERAGE_ACYL_RESIDUE.items():
        elements[element] = elements.get(element, Decimal("0")) + r_count * count
    preferred = ("C", "H", "N", "O", "P", "S")
    order = [key for key in preferred if key in elements]
    order.extend(sorted(set(elements) - set(preferred)))
    return "".join(
        element
        + (
            ""
            if elements[element] == 1
            else _format_count(elements[element])
        )
        for element in order
        if elements[element] != 0
    )


def scaled_pool_formula(formula: str) -> str:
    """Return the integer formula for one 125-molecule pseudo-pool unit."""

    from cobra.core import Metabolite

    probe = Metabolite("_scaled_formula_probe", formula=formula)
    elements = {
        element: Decimal(str(count)) * POOL_UNIT_SCALE
        for element, count in probe.elements.items()
    }
    r_count = elements.pop("R", Decimal("0"))
    if r_count <= 0:
        raise ValueError(f"Expected an R placeholder in formula {formula!r}")
    for element, count in AVERAGE_ACYL_RESIDUE.items():
        elements[element] = (
            elements.get(element, Decimal("0")) + r_count * count
        )
    if any(value != value.to_integral_value() for value in elements.values()):
        raise ValueError(f"Pool formula cannot be integer-scaled: {formula!r}")
    preferred = ("C", "H", "N", "O", "P", "S")
    order = [key for key in preferred if key in elements]
    order.extend(sorted(set(elements) - set(preferred)))
    return "".join(
        element
        + (
            ""
            if elements[element] == 1
            else str(int(elements[element]))
        )
        for element in order
        if elements[element] != 0
    )


def _reaction_stoichiometry(model: Any) -> dict[str, dict[str, float]]:
    return {
        reaction.id: {
            metabolite.id: float(coefficient)
            for metabolite, coefficient in reaction.metabolites.items()
        }
        for reaction in model.reactions
    }


def _reaction_properties(model: Any) -> dict[str, tuple[float, float, str]]:
    return {
        reaction.id: (
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            reaction.gene_reaction_rule,
        )
        for reaction in model.reactions
    }


def _objective_coefficients(model: Any) -> dict[str, float]:
    from cobra.util.solver import linear_reaction_coefficients

    return {
        reaction.id: float(coefficient)
        for reaction, coefficient in linear_reaction_coefficients(model).items()
    }


def _internal_unbalanced(model: Any) -> set[str]:
    return {
        reaction.id
        for reaction in model.reactions
        if not reaction.boundary and reaction.check_mass_balance()
    }


def _strict_mass_balance(reaction: Any) -> bool:
    balance: dict[str, float] = {}
    for metabolite, coefficient in reaction.metabolites.items():
        elements = metabolite.elements
        if not elements:
            return False
        for element, amount in elements.items():
            balance[element] = (
                balance.get(element, 0.0) + coefficient * amount
            )
    return all(amount == 0 for amount in balance.values())


def _strict_charge_balance(reaction: Any) -> bool:
    charge = 0.0
    for metabolite, coefficient in reaction.metabolites.items():
        if metabolite.charge is None:
            return False
        charge += coefficient * metabolite.charge
    return charge == 0


def _weighted_pool_formula(reaction: Any, *, reactants: bool) -> dict[str, Decimal]:
    result: dict[str, Decimal] = {}
    selected = [
        (metabolite, coefficient)
        for metabolite, coefficient in reaction.metabolites.items()
        if (coefficient < 0) is reactants
        and metabolite.id not in {"t66acylcoa[c]", "t66fa[c]"}
    ]
    total = sum(Decimal(str(abs(coefficient))) for _, coefficient in selected)
    if total <= 0:
        raise ValueError(f"{reaction.id} has no registered pool composition")
    for metabolite, coefficient in selected:
        weight = Decimal(str(abs(coefficient)))
        for element, count in metabolite.elements.items():
            result[element] = (
                result.get(element, Decimal("0"))
                + weight * Decimal(str(count))
            )
    return {
        element: amount / total
        for element, amount in result.items()
    }


def _repair_model(model: Any) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    repair_rows: list[dict[str, str]] = []
    before_equations = {
        rid: model.reactions.get_by_id(rid).reaction
        for rid in MEMOTE_BALANCE_REACTION_IDS
    }
    before_balances = {
        rid: _json_balance(model.reactions.get_by_id(rid))
        for rid in MEMOTE_BALANCE_REACTION_IDS
    }

    lipid_rows: list[dict[str, str]] = []
    for metabolite_id in LIPID_PSEUDO_METABOLITE_IDS:
        metabolite = model.metabolites.get_by_id(metabolite_id)
        old_formula = metabolite.formula
        old_charge = metabolite.charge
        new_formula = scaled_pool_formula(old_formula)
        metabolite.formula = new_formula
        metabolite.charge = int(
            Decimal(str(old_charge)) * POOL_UNIT_SCALE
        )
        lipid_rows.append(
            {
                "metabolite_id": metabolite_id,
                "metabolite_name": metabolite.name,
                "old_formula": old_formula,
                "new_formula": new_formula,
                "old_charge": str(old_charge),
                "new_charge": str(metabolite.charge),
                "method": (
                    "R := C17.112H30.848; "
                    "one pool unit := 125 average molecules"
                ),
            }
        )

    # Restore a finite, computable representative of the KEGG generic peptide.
    model.metabolites.get_by_id("pt[c]").formula = "C6H8N3O4R3"

    # KEGG C04748; v0.2 contained an erroneous extra C2H2NOR group.
    model.metabolites.get_by_id("pcsfcysme[c]").formula = "C21H35N2O3SR"

    # The inherited tag[c]/tag[e] placeholders have no formula, so MEMOTE
    # cannot assess their otherwise identity-preserving transport. Use the
    # already composition-resolved tagly[c] pool as the shared representative
    # in both compartments. This changes metadata only: tag_te remains closed
    # and no stoichiometry, bound, GPR, or objective coefficient is changed.
    tag_template = model.metabolites.get_by_id("tagly[c]")
    for metabolite_id in TAG_POOL_METABOLITE_IDS:
        metabolite = model.metabolites.get_by_id(metabolite_id)
        metabolite.formula = tag_template.formula
        metabolite.charge = tag_template.charge

    # R04313 uses generic polymers. In this model one protein pseudo-pool unit
    # is the aggregate cleavage coproduct, so one water and one protein unit
    # preserve the intended hydrolysis without duplicating the pool.
    reaction = model.reactions.get_by_id("AUR1079")
    reaction.add_metabolites(
        {
            model.metabolites.get_by_id("h2o[c]"): 1.0,
            model.metabolites.get_by_id("protein[c]"): -1.0,
        }
    )

    # KEGG R11766 omits the oxidant. Published chemistry identifies the
    # tetrahydropterin-to-sepiapterin direction as non-enzymatic air oxidation.
    reaction = model.reactions.get_by_id("AUR1150")
    reaction.subtract_metabolites(dict(reaction.metabolites))
    reaction.add_metabolites(
        {
            model.metabolites.get_by_id("HC01254[c]"): -1.0,
            model.metabolites.get_by_id("o2[c]"): -0.5,
            model.metabolites.get_by_id("sepiapt[c]"): 1.0,
            model.metabolites.get_by_id("h2o[c]"): 1.0,
        }
    )
    reaction.name = "Non-enzymatic oxidation to sepiapterin"

    # MEMOTE 0.17 requires exact floating-point equality rather than a
    # tolerance. Express every average lipid pseudo-metabolite as a rational
    # 125-molecule pool unit, then rescale each affected reaction and bound so
    # that physical flux capacities are unchanged. AUR2031/AUR2032 use the
    # original per-mille composition coefficients, hence their exact integer
    # normalization is 1000 substrate units to 8 pool units.
    lipid_metabolites = {
        model.metabolites.get_by_id(metabolite_id)
        for metabolite_id in LIPID_PSEUDO_METABOLITE_IDS
    }
    for reaction in model.reactions:
        if not lipid_metabolites.intersection(reaction.metabolites):
            continue
        old_stoichiometry = dict(reaction.metabolites)
        reaction.subtract_metabolites(old_stoichiometry)
        if reaction.id in {"AUR2031", "AUR2032"}:
            reaction_scale = COMPOSITION_REACTION_SCALE
            new_stoichiometry = {
                metabolite: float(
                    Decimal(str(coefficient))
                    * (
                        COMPOSITION_POOL_COEFFICIENT_SCALE
                        if metabolite in lipid_metabolites
                        else COMPOSITION_REACTION_SCALE
                    )
                )
                for metabolite, coefficient in old_stoichiometry.items()
            }
        else:
            reaction_scale = POOL_UNIT_SCALE
            new_stoichiometry = {
                metabolite: float(
                    Decimal(str(coefficient))
                    * (
                        Decimal("1")
                        if metabolite in lipid_metabolites
                        else POOL_UNIT_SCALE
                    )
                )
                for metabolite, coefficient in old_stoichiometry.items()
            }
        reaction.add_metabolites(new_stoichiometry)
        reaction.bounds = (
            reaction.lower_bound / float(reaction_scale),
            reaction.upper_bound / float(reaction_scale),
        )

    for rid in MEMOTE_BALANCE_REACTION_IDS:
        reaction = model.reactions.get_by_id(rid)
        repair_rows.append(
            {
                "reaction_id": rid,
                "reaction_name": reaction.name,
                "bounds": f"[{reaction.lower_bound:g}, {reaction.upper_bound:g}]",
                "gpr": reaction.gene_reaction_rule,
                "before_equation": before_equations[rid],
                "after_equation": reaction.reaction,
                "before_imbalance": before_balances[rid],
                "after_imbalance": _json_balance(reaction),
                "rationale": REPAIR_RATIONALES[rid],
            }
        )
    return repair_rows, lipid_rows


def _write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=tuple(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def build_v02_balance_repaired(
    source_model: Path,
    output_directory: Path,
) -> dict[str, Any]:
    """Build and audit v0.2-balance-repaired from the frozen v0.2 payload."""

    source_model = source_model.resolve()
    output_directory = output_directory.resolve()
    if sha256_file(source_model) != EXPECTED_SOURCE_SHA256:
        raise ValueError("Source model SHA-256 does not match frozen iHX308 v0.2")
    source = read_sbml_model(str(source_model))
    if _counts(source) != EXPECTED_COUNTS:
        raise ValueError(f"Unexpected source counts: {_counts(source)}")

    before_stoichiometry = _reaction_stoichiometry(source)
    before_properties = _reaction_properties(source)
    before_objective = _objective_coefficients(source)
    before_bad = _internal_unbalanced(source)
    before_flux = float(source.slim_optimize())
    for rid in TARGET_REACTION_IDS:
        if not source.reactions.get_by_id(rid).check_mass_balance():
            raise ValueError(f"{rid} is not imbalanced in the frozen source")
    if _strict_mass_balance(source.reactions.get_by_id("tag_te")):
        raise ValueError("tag_te is unexpectedly formula-complete in the source")

    model = source.copy()
    repair_rows, lipid_rows = _repair_model(model)
    model.id = "iHX308_GEM_v0_2_balance_repaired"
    model.name = "iHX308 GEM v0.2 balance-repaired"

    if _counts(model) != EXPECTED_COUNTS:
        raise AssertionError("Entity counts changed during balance repair")
    if _objective_coefficients(model) != before_objective:
        raise AssertionError("Objective definition changed during balance repair")
    after_properties = _reaction_properties(model)
    changed_bounds = sorted(
        rid
        for rid in before_properties
        if before_properties[rid][:2] != after_properties[rid][:2]
    )
    changed_gprs = sorted(
        rid
        for rid in before_properties
        if before_properties[rid][2] != after_properties[rid][2]
    )
    if changed_gprs:
        raise AssertionError(f"GPR changed during balance repair: {changed_gprs}")
    after_stoichiometry = _reaction_stoichiometry(model)
    changed_stoichiometry = sorted(
        rid
        for rid in before_stoichiometry
        if before_stoichiometry[rid] != after_stoichiometry[rid]
    )
    unit_normalized_reactions = sorted(
        reaction.id
        for reaction in model.reactions
        if any(
            metabolite.id in LIPID_PSEUDO_METABOLITE_IDS
            for metabolite in reaction.metabolites
        )
    )
    lipid_id_set = set(LIPID_PSEUDO_METABOLITE_IDS)
    unit_stoichiometry_changes = {
        reaction.id
        for reaction in source.reactions
        if any(
            metabolite.id in lipid_id_set
            for metabolite in reaction.metabolites
        )
        and (
            reaction.id in {"AUR2031", "AUR2032"}
            or any(
                metabolite.id not in lipid_id_set
                for metabolite in reaction.metabolites
            )
        )
    }
    expected_stoichiometry_changes = sorted(
        unit_stoichiometry_changes | {"AUR1079", "AUR1150"}
    )
    if changed_stoichiometry != expected_stoichiometry_changes:
        raise AssertionError("Stoichiometric change scope drift")
    if changed_bounds != sorted(
        rid
        for rid in unit_normalized_reactions
        if before_properties[rid][:2] != (0.0, 0.0)
    ):
        raise AssertionError("Bound unit-normalization scope drift")
    for rid in MEMOTE_BALANCE_REACTION_IDS:
        reaction = model.reactions.get_by_id(rid)
        if not _strict_mass_balance(reaction):
            raise AssertionError(f"{rid} remains formally unbalanced")
        if not _strict_charge_balance(reaction):
            raise AssertionError(f"{rid} remains charge unbalanced")
    after_bad = _internal_unbalanced(model)
    new_bad = sorted(after_bad - before_bad)
    if new_bad:
        raise AssertionError(f"Repair introduced new imbalances: {new_bad}")
    after_flux = float(model.slim_optimize())
    if not isclose(after_flux, before_flux, rel_tol=1e-9, abs_tol=1e-12):
        raise AssertionError(
            f"Default objective changed: {before_flux} -> {after_flux}"
        )

    acylcoa_formula = _weighted_pool_formula(
        model.reactions.get_by_id("AUR2031"),
        reactants=True,
    )
    fatty_acid_formula = _weighted_pool_formula(
        model.reactions.get_by_id("AUR2032"),
        reactants=False,
    )
    if acylcoa_formula != {
        "C": Decimal("39.112"),
        "H": Decimal("61.848"),
        "N": Decimal("7.000"),
        "O": Decimal("17.000"),
        "P": Decimal("3.000"),
        "S": Decimal("1.000"),
    }:
        raise AssertionError(f"Unexpected acyl-CoA average: {acylcoa_formula}")
    if fatty_acid_formula != {
        "C": Decimal("18.112"),
        "H": Decimal("30.848"),
        "O": Decimal("2.000"),
    }:
        raise AssertionError(
            f"Unexpected fatty-acid average: {fatty_acid_formula}"
        )

    output_directory.mkdir(parents=True, exist_ok=True)
    model_path = (
        output_directory
        / "iHX308-GEM-v0.2-balance-repaired-simulation-ready.xml"
    )
    write_sbml_model(model, str(model_path))
    roundtrip = read_sbml_model(str(model_path))
    for rid in MEMOTE_BALANCE_REACTION_IDS:
        reaction = roundtrip.reactions.get_by_id(rid)
        if not _strict_mass_balance(reaction):
            raise AssertionError(f"{rid} failed SBML round-trip balance")
        if not _strict_charge_balance(reaction):
            raise AssertionError(f"{rid} failed SBML round-trip charge balance")
    if not isclose(
        float(roundtrip.slim_optimize()),
        before_flux,
        rel_tol=1e-9,
        abs_tol=1e-12,
    ):
        raise AssertionError("Default objective changed after SBML round-trip")

    repair_ledger = output_directory / "reaction_repair_ledger.tsv"
    lipid_ledger = output_directory / "lipid_formula_ledger.tsv"
    _write_tsv(repair_ledger, repair_rows)
    _write_tsv(lipid_ledger, lipid_rows)
    manifest = {
        "status": "BUILT_V02_BALANCE_REPAIRED",
        "version": "v0.2-balance-repaired",
        "source_model": {
            "sha256": EXPECTED_SOURCE_SHA256,
            "counts": EXPECTED_COUNTS,
            "default_objective_flux": before_flux,
            "formal_unbalanced_reactions": sorted(before_bad),
        },
        "intervention": {
            "target_reaction_ids": list(MEMOTE_BALANCE_REACTION_IDS),
            "reactions_deleted": [],
            "swap_constraints_added": False,
            "bounds_changed_for_unit_normalization": changed_bounds,
            "gpr_changed": False,
            "objective_changed": False,
            "stoichiometry_changed_reactions": changed_stoichiometry,
            "formula_changed_metabolites": (
                len(LIPID_PSEUDO_METABOLITE_IDS)
                + len(TAG_POOL_METABOLITE_IDS)
                + 2
            ),
            "lipid_pseudo_metabolites_reparameterized": len(
                LIPID_PSEUDO_METABOLITE_IDS
            ),
            "average_acyl_residue_formula": "C17.112H30.848",
            "lipid_pool_unit_scale": int(POOL_UNIT_SCALE),
            "composition_reaction_scale": int(COMPOSITION_REACTION_SCALE),
            "physical_flux_capacity_changed": False,
        },
        "output_model": {
            "path": model_path.as_posix(),
            "sha256": sha256_file(model_path),
            "counts": _counts(roundtrip),
            "default_objective_flux": float(roundtrip.slim_optimize()),
            "formal_unbalanced_reactions": sorted(
                _internal_unbalanced(roundtrip)
            ),
        },
        "artifacts": {
            repair_ledger.name: sha256_file(repair_ledger),
            lipid_ledger.name: sha256_file(lipid_ledger),
        },
    }
    manifest_path = output_directory / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return manifest


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _memote_score(path: Path) -> float:
    for row in _read_tsv(path):
        if row["identifier"] == "memote_total_score":
            return float(row["score"])
    raise ValueError(f"No MEMOTE total score in {path}")


def _memote_balance_failures(path: Path) -> tuple[list[str], list[str]]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        tests = json.load(handle)["tests"]
    return (
        list(tests["test_reaction_mass_balance"]["data"]),
        list(tests["test_reaction_charge_balance"]["data"]),
    )


def write_comparison_report(
    *,
    source_model: Path,
    repaired_root: Path,
    source_qa_root: Path,
    report_directory: Path,
) -> dict[str, Any]:
    """Write a license-safe, hash-bound v0.2 paired comparison report."""

    repaired_model = (
        repaired_root
        / "iHX308-GEM-v0.2-balance-repaired-simulation-ready.xml"
    )
    local_manifest = json.loads(
        (repaired_root / "manifest.json").read_text(encoding="utf-8")
    )
    if sha256_file(source_model) != EXPECTED_SOURCE_SHA256:
        raise ValueError("Source model hash drift")
    if sha256_file(repaired_model) != local_manifest["output_model"]["sha256"]:
        raise ValueError("Repaired model hash drift")

    source = read_sbml_model(str(source_model))
    repaired = read_sbml_model(str(repaired_model))
    source_score = _memote_score(
        source_qa_root / "memote/simulation_ready/memote_scorecard.tsv"
    )
    repaired_score = _memote_score(repaired_root / "memote/memote_scorecard.tsv")
    source_mass, source_charge = _memote_balance_failures(
        source_qa_root / "memote/simulation_ready/memote.json.gz"
    )
    repaired_mass, repaired_charge = _memote_balance_failures(
        repaired_root / "memote/memote.json.gz"
    )
    source_tasks = {
        row["task_id"]: row
        for row in _read_tsv(
            source_qa_root / "metabolic_tasks_simulation_ready.tsv"
        )
    }
    repaired_tasks = {
        row["task_id"]: row
        for row in _read_tsv(repaired_root / "metabolic_tasks.tsv")
    }
    if set(source_tasks) != set(repaired_tasks):
        raise ValueError("Task identities differ between paired models")

    metrics = [
        ("reactions", "count", len(source.reactions), len(repaired.reactions)),
        ("metabolites", "count", len(source.metabolites), len(repaired.metabolites)),
        ("genes", "count", len(source.genes), len(repaired.genes)),
        (
            "default_biomass_flux",
            "mmol gDW^-1 h^-1",
            float(source.slim_optimize()),
            float(repaired.slim_optimize()),
        ),
        ("memote_total_score", "fraction", source_score, repaired_score),
        (
            "memote_mass_balance_failures",
            "count",
            len(source_mass),
            len(repaired_mass),
        ),
        (
            "memote_charge_balance_failures",
            "count",
            len(source_charge),
            len(repaired_charge),
        ),
        (
            "target_six_formal_imbalances",
            "count",
            sum(
                bool(source.reactions.get_by_id(rid).check_mass_balance())
                for rid in TARGET_REACTION_IDS
            ),
            sum(
                bool(repaired.reactions.get_by_id(rid).check_mass_balance())
                for rid in TARGET_REACTION_IDS
            ),
        ),
        (
            "metabolic_tasks_pass",
            "count",
            sum(row["status"] == "PASS" for row in source_tasks.values()),
            sum(row["status"] == "PASS" for row in repaired_tasks.values()),
        ),
        (
            "metabolic_tasks_fail",
            "count",
            sum(row["status"] == "FAIL" for row in source_tasks.values()),
            sum(row["status"] == "FAIL" for row in repaired_tasks.values()),
        ),
        (
            "metabolic_tasks_error",
            "count",
            sum(row["status"] == "ERROR" for row in source_tasks.values()),
            sum(row["status"] == "ERROR" for row in repaired_tasks.values()),
        ),
    ]
    metric_rows = [
        {
            "metric": metric,
            "unit": unit,
            "v0.2": f"{before:.12g}",
            "v0.2-balance-repaired": f"{after:.12g}",
            "delta": (
                "+0"
                if isclose(after, before, rel_tol=1e-12, abs_tol=1e-12)
                else f"{after - before:+.12g}"
            ),
        }
        for metric, unit, before, after in metrics
    ]
    task_rows = []
    for task_id in sorted(source_tasks):
        unit_scale = int(POOL_UNIT_SCALE) if task_id == "TAG_SYNTHESIS" else 1
        raw_flux = repaired_tasks[task_id]["objective_flux"]
        physical_flux = raw_flux
        if unit_scale != 1:
            physical_flux = ";".join(
                f"{float(value) * unit_scale:.12g}"
                for value in raw_flux.split(";")
                if value
            )
        task_rows.append(
            {
                "task_id": task_id,
                "v0.2_status": source_tasks[task_id]["status"],
                "v0.2-balance-repaired_status": repaired_tasks[task_id]["status"],
                "v0.2_objective_flux": source_tasks[task_id]["objective_flux"],
                "v0.2-balance-repaired_raw_objective_flux": raw_flux,
                "pool_unit_scale": str(unit_scale),
                "v0.2-balance-repaired_physical_equivalent_flux": physical_flux,
            }
        )

    report_directory.mkdir(parents=True, exist_ok=True)
    _write_tsv(report_directory / "paired_metrics.tsv", metric_rows)
    _write_tsv(report_directory / "task_comparison.tsv", task_rows)
    report_manifest = {
        "status": "V02_BALANCE_REPAIR_COMPARISON_COMPLETE",
        "release_candidate": (
            all(row["status"] == "PASS" for row in repaired_tasks.values())
            and not repaired_mass
            and not repaired_charge
        ),
        "release_eligible": False,
        "release_eligibility_reason": (
            "Scientific candidate complete; project-owner acceptance and "
            "branch-level merge/release audit remain required."
        ),
        "version": "v0.2-balance-repaired",
        "target_reactions": list(MEMOTE_BALANCE_REACTION_IDS),
        "reactions_deleted": [],
        "swap_constraints_added": False,
        "source_model_sha256": EXPECTED_SOURCE_SHA256,
        "repaired_model_sha256": sha256_file(repaired_model),
        "memote": {
            "v0.2": source_score,
            "v0.2-balance-repaired": repaired_score,
        },
        "tasks": {
            "total": len(repaired_tasks),
            "pass": sum(
                row["status"] == "PASS" for row in repaired_tasks.values()
            ),
            "fail": sum(
                row["status"] == "FAIL" for row in repaired_tasks.values()
            ),
            "error": sum(
                row["status"] == "ERROR" for row in repaired_tasks.values()
            ),
        },
        "local_build_manifest_sha256": sha256_file(
            repaired_root / "manifest.json"
        ),
    }
    (report_directory / "manifest.json").write_text(
        json.dumps(report_manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return report_manifest
