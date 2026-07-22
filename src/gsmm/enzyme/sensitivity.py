"""Parameter-scenario helpers for HX-308 enzyme-constrained models."""

from __future__ import annotations

import math
from typing import Mapping, Sequence


def scenario_kcat(
    row: Mapping[str, str], scenario: str, *, ml_only: bool = False
) -> float:
    if scenario not in {"lower", "point", "upper"}:
        raise ValueError(f"Unsupported kcat scenario: {scenario}")
    if ml_only and not row["source_category"].startswith("ml_kcat_"):
        scenario = "point"
    column = {
        "lower": "kcat_lower_s",
        "point": "kcat_s",
        "upper": "kcat_upper_s",
    }[scenario]
    value = float(row[column])
    if value <= 0:
        raise ValueError(f"Non-positive kcat in {row['base_reaction_id']}: {value}")
    return value


def apply_kcat_scenario(
    model: object,
    rows: Sequence[Mapping[str, str]],
    scenario: str,
    *,
    ml_only: bool = False,
) -> int:
    """Replace catalytic coefficients in an already constructed ecModel.

    The model structure is invariant across kcat scenarios. Updating the protein
    stoichiometry and the corresponding optlang constraint coefficient is
    therefore numerically equivalent to rebuilding the full explicit model, but
    avoids repeating direction/isozyme expansion for every sensitivity endpoint.
    """

    changed = 0
    for row in rows:
        point_kcat = float(row["kcat_s"])
        target_kcat = scenario_kcat(row, scenario, ml_only=ml_only)
        if math.isclose(target_kcat, point_kcat, rel_tol=0.0, abs_tol=0.0):
            continue
        reaction_id = (
            f"EC_{row['base_reaction_id']}_{row['direction']}"
            f"__E{int(row['enzyme_index']):03d}"
        )
        reaction = model.reactions.get_by_id(reaction_id)
        point_coefficient = -1.0 / (point_kcat * 3600.0)
        target_coefficient = -1.0 / (target_kcat * 3600.0)
        genes = tuple(part for part in row["genes"].split(";") if part)
        if not genes:
            raise ValueError(f"No genes in sensitivity row for {reaction_id}")
        for gene_id in genes:
            protein = model.metabolites.get_by_id(f"prot_{gene_id}")
            current = reaction.metabolites.get(protein)
            if current is None or not math.isclose(
                current, point_coefficient, rel_tol=1e-8, abs_tol=1e-15
            ):
                raise ValueError(
                    f"Canonical coefficient mismatch for {reaction_id}/{gene_id}: "
                    f"expected {point_coefficient}, observed {current}"
                )
            reaction._metabolites[protein] = target_coefficient
            protein.constraint.set_linear_coefficients(
                {
                    reaction.forward_variable: target_coefficient,
                    reaction.reverse_variable: -target_coefficient,
                }
            )
        reaction.annotation["hx308.kcat_s"] = str(target_kcat)
        changed += 1
    return changed
