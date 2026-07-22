"""Build an explicit, traceable full enzyme-constrained COBRA model."""

from __future__ import annotations

import ast
from dataclasses import dataclass
from itertools import product
from typing import Iterable, Mapping, Sequence

from cobra import Metabolite, Model, Reaction
from cobra.core import Group
from cobra.core.gene import GPR
from cobra.util.solver import linear_reaction_coefficients, set_objective


def _merge_complexes(parts: Iterable[tuple[str, ...]]) -> tuple[str, ...]:
    return tuple(sorted({gene for part in parts for gene in part}))


def _dnf(node: ast.AST) -> list[tuple[str, ...]]:
    if isinstance(node, ast.Name):
        return [(node.id,)]
    if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
        return [branch for child in node.values for branch in _dnf(child)]
    if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.And):
        children = [_dnf(child) for child in node.values]
        return [_merge_complexes(combo) for combo in product(*children)]
    if isinstance(node, ast.Expression) or isinstance(node, GPR):
        return _dnf(node.body)
    raise ValueError(f"Unsupported GPR AST node: {ast.dump(node)}")


def gpr_to_dnf(rule: str) -> tuple[tuple[str, ...], ...]:
    """Return unique isozyme branches, each represented by required subunits."""

    if not rule.strip():
        return ()
    expression = GPR.from_string(rule)
    branches = _dnf(expression)
    return tuple(dict.fromkeys(tuple(sorted(branch)) for branch in branches))


@dataclass(frozen=True)
class ProteinParameter:
    gene_id: str
    molecular_weight_da: float
    sequence_sha256: str
    readiness: str
    readiness_reason: str
    mw_status: str = "calculated_full_length_sequence"


@dataclass(frozen=True)
class ReactionParameter:
    base_reaction_id: str
    direction: str
    enzyme_index: int
    genes: tuple[str, ...]
    kcat_s: float
    kcat_lower_s: float
    kcat_upper_s: float
    ec_numbers: tuple[str, ...]
    source_category: str
    selection_rule: str
    candidate_count: int


@dataclass(frozen=True)
class BuildResult:
    model: Model
    crosswalk: tuple[dict[str, object], ...]
    usage_registry: tuple[dict[str, object], ...]
    skipped: tuple[dict[str, object], ...]


class EnzymeConstraintBuilder:
    """Expand GPR reactions into direction- and enzyme-specific reactions."""

    def __init__(
        self,
        base_model: Model,
        proteins: Mapping[str, ProteinParameter],
        parameters: Sequence[ReactionParameter],
        *,
        protein_pool_bound_g_gdw: float,
        model_id: str,
    ):
        self.base_model = base_model
        self.proteins = proteins
        self.parameters = parameters
        self.protein_pool_bound_g_gdw = protein_pool_bound_g_gdw
        self.model_id = model_id

    @staticmethod
    def _derived_id(parameter: ReactionParameter) -> str:
        return (
            f"EC_{parameter.base_reaction_id}_{parameter.direction}"
            f"__E{parameter.enzyme_index:03d}"
        )

    @staticmethod
    def _capacity_ids(base_reaction_id: str, direction: str) -> tuple[str, str]:
        return (
            f"cap_{base_reaction_id}_{direction}",
            f"arm_{base_reaction_id}_{direction}",
        )

    @staticmethod
    def _direction_bounds(base: Reaction, direction: str) -> tuple[float, float]:
        if direction == "forward":
            return max(0.0, base.lower_bound), max(0.0, base.upper_bound)
        if direction == "reverse":
            return max(0.0, -base.upper_bound), max(0.0, -base.lower_bound)
        raise ValueError(f"Unsupported reaction direction: {direction}")

    def build(self) -> BuildResult:
        model = self.base_model.copy()
        objective_coefficients = linear_reaction_coefficients(model)
        model.id = self.model_id
        model.name = f"{self.base_model.name or self.base_model.id} enzyme-constrained"
        model.annotation.update(
            {
                "hx308.ec_framework": "validated_python_full_explicit",
                "hx308.ec_kcat_unit": "1 / second",
                "hx308.ec_protein_pool_basis": "gram_protein / gram_dry_weight",
                "hx308.ec_status": "provisional_parameterized",
            }
        )

        pool = Metabolite(
            "prot_pool",
            name="Shared metabolic protein pool",
            compartment="prot_pool",
        )
        pool.annotation = {
            "sbo": "SBO:0000252",
            "hx308.unit": "gram_protein / gram_dry_weight",
        }
        pool_exchange = Reaction("prot_pool_exchange")
        pool_exchange.name = "Available shared metabolic protein pool"
        pool_exchange.bounds = (0.0, self.protein_pool_bound_g_gdw)
        pool_exchange.add_metabolites({pool: 1.0})
        pool_exchange.annotation = {
            "sbo": "SBO:0000628",
            "hx308.pool_bound_g_per_gdw": str(self.protein_pool_bound_g_gdw),
        }
        model.add_reactions([pool_exchange])

        protein_metabolites: dict[str, Metabolite] = {}
        for gene_id, parameter in sorted(self.proteins.items()):
            prot = Metabolite(
                f"prot_{gene_id}",
                name=f"Protein {gene_id}",
                compartment="enzyme",
            )
            prot.annotation = {
                "sbo": "SBO:0000252",
                "hx308.gene_id": gene_id,
                "hx308.sequence_sha256": parameter.sequence_sha256,
                "hx308.molecular_weight_da": str(parameter.molecular_weight_da),
                "hx308.readiness": parameter.readiness,
                "hx308.mw_status": parameter.mw_status,
            }
            draw = Reaction(f"draw_prot_{gene_id}")
            draw.name = f"Draw protein {gene_id} from shared pool"
            draw.bounds = (0.0, 1000.0)
            draw.add_metabolites(
                {pool: -(parameter.molecular_weight_da / 1000.0), prot: 1.0}
            )
            draw.annotation = {
                "sbo": "SBO:0000631",
                "hx308.gene_id": gene_id,
                "hx308.mass_coefficient_g_per_mmol": str(
                    parameter.molecular_weight_da / 1000.0
                ),
            }
            model.add_reactions([draw])
            protein_metabolites[gene_id] = prot

        protein_group = Group("Protein", name="Enzyme constraint proteins")
        protein_group.kind = "classification"
        protein_group.add_members(list(protein_metabolites.values()))
        model.add_groups([protein_group])

        grouped: dict[str, list[ReactionParameter]] = {}
        for parameter in self.parameters:
            grouped.setdefault(parameter.base_reaction_id, []).append(parameter)

        crosswalk: list[dict[str, object]] = []
        usage_registry: list[dict[str, object]] = []
        skipped: list[dict[str, object]] = []
        to_remove: list[Reaction] = []
        derived_reactions: list[Reaction] = []
        capacity_reactions: list[Reaction] = []
        derived_objective_coefficients: dict[Reaction, float] = {}

        for base_reaction_id, reaction_parameters in sorted(grouped.items()):
            base = model.reactions.get_by_id(base_reaction_id)
            created_for_base = 0
            capacities: dict[str, tuple[Metabolite, Reaction, tuple[float, float]]] = {}
            for parameter in sorted(
                reaction_parameters,
                key=lambda item: (item.direction, item.enzyme_index),
            ):
                missing = [gene for gene in parameter.genes if gene not in self.proteins]
                if missing:
                    skipped.append(
                        {
                            "reaction_id": base_reaction_id,
                            "direction": parameter.direction,
                            "enzyme_index": parameter.enzyme_index,
                            "reason": "missing_or_blocked_protein_parameter",
                            "genes": ";".join(missing),
                        }
                    )
                    continue
                if parameter.direction not in capacities:
                    capacity_metabolite_id, capacity_reaction_id = self._capacity_ids(
                        base.id, parameter.direction
                    )
                    capacity = Metabolite(
                        capacity_metabolite_id,
                        name=f"Shared {base.id} {parameter.direction} flux capacity",
                        compartment="enzyme_capacity",
                    )
                    capacity.annotation = {
                        "sbo": "SBO:0000252",
                        "hx308.base_reaction_id": base.id,
                        "hx308.ec_direction": parameter.direction,
                        "hx308.role": "shared_direction_capacity",
                    }
                    arm = Reaction(capacity_reaction_id)
                    arm.name = f"{base.name or base.id} [{parameter.direction} capacity arm]"
                    direction_bounds = self._direction_bounds(base, parameter.direction)
                    arm.bounds = direction_bounds
                    arm.add_metabolites({capacity: 1.0})
                    arm.annotation = {
                        "sbo": "SBO:0000631",
                        "hx308.base_reaction_id": base.id,
                        "hx308.ec_direction": parameter.direction,
                        "hx308.role": "shared_direction_capacity_arm",
                    }
                    capacities[parameter.direction] = (
                        capacity,
                        arm,
                        direction_bounds,
                    )
                    capacity_reactions.append(arm)
                capacity, arm, direction_bounds = capacities[parameter.direction]
                derived = Reaction(self._derived_id(parameter))
                derived.name = (
                    f"{base.name or base.id} [{parameter.direction}; "
                    f"enzyme {parameter.enzyme_index}]"
                )
                derived.bounds = (0.0, direction_bounds[1])
                sign = 1.0 if parameter.direction == "forward" else -1.0
                stoichiometry = {met: sign * coeff for met, coeff in base.metabolites.items()}
                stoichiometry[capacity] = -1.0
                catalytic_coefficient = -1.0 / (parameter.kcat_s * 3600.0)
                for gene_id in parameter.genes:
                    stoichiometry[protein_metabolites[gene_id]] = catalytic_coefficient
                derived.add_metabolites(stoichiometry)
                derived.gene_reaction_rule = " and ".join(parameter.genes)
                derived.annotation = dict(base.annotation)
                derived.annotation.update(
                    {
                        "hx308.base_reaction_id": base.id,
                        "hx308.ec_direction": parameter.direction,
                        "hx308.enzyme_entity_id": (
                            f"{base.id}_{parameter.direction}_E{parameter.enzyme_index:03d}"
                        ),
                        "hx308.kcat_s": str(parameter.kcat_s),
                        "hx308.kcat_source_category": parameter.source_category,
                        "hx308.complex_stoichiometry": "unit_per_GPR_AND_leaf_assumption",
                        "hx308.capacity_reaction_id": arm.id,
                    }
                )
                derived_reactions.append(derived)
                if base in objective_coefficients:
                    derived_objective_coefficients[derived] = (
                        objective_coefficients[base] * sign
                    )
                created_for_base += 1
                crosswalk.append(
                    {
                        "base_reaction_id": base.id,
                        "ec_reaction_id": derived.id,
                        "direction": parameter.direction,
                        "enzyme_entity_id": derived.annotation[
                            "hx308.enzyme_entity_id"
                        ],
                        "base_lower_bound": base.lower_bound,
                        "base_upper_bound": base.upper_bound,
                        "direction_lower_bound": direction_bounds[0],
                        "direction_upper_bound": direction_bounds[1],
                        "capacity_metabolite_id": capacity.id,
                        "capacity_reaction_id": arm.id,
                    }
                )
                for gene_id in parameter.genes:
                    usage_registry.append(
                        {
                            "ec_reaction_id": derived.id,
                            "base_reaction_id": base.id,
                            "direction": parameter.direction,
                            "enzyme_entity_id": derived.annotation[
                                "hx308.enzyme_entity_id"
                            ],
                            "gene_id": gene_id,
                            "protein_id": f"prot_{gene_id}",
                            "subunit_stoichiometry": 1,
                            "kcat_s": parameter.kcat_s,
                            "catalytic_coefficient_h": -catalytic_coefficient,
                            "kcat_source_category": parameter.source_category,
                        }
                    )
            if created_for_base:
                to_remove.append(base)

        model.remove_reactions(to_remove, remove_orphans=False)
        model.add_reactions([*capacity_reactions, *derived_reactions])
        retained_objective_coefficients = {
            reaction: coefficient
            for reaction, coefficient in objective_coefficients.items()
            if reaction not in to_remove
        }
        set_objective(
            model,
            {**retained_objective_coefficients, **derived_objective_coefficients},
        )
        return BuildResult(
            model=model,
            crosswalk=tuple(crosswalk),
            usage_registry=tuple(usage_registry),
            skipped=tuple(skipped),
        )
