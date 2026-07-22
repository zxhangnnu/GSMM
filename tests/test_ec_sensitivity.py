import pytest
from cobra import Metabolite, Model, Reaction

from gsmm.enzyme.construction import (
    EnzymeConstraintBuilder,
    ProteinParameter,
    ReactionParameter,
)
from gsmm.enzyme.sensitivity import apply_kcat_scenario, scenario_kcat


ROW = {
    "base_reaction_id": "R1",
    "source_category": "ml_kcat_single_model",
    "kcat_s": "10",
    "kcat_lower_s": "1",
    "kcat_upper_s": "100",
}


def test_scenario_kcat_respects_ml_only_scope():
    assert scenario_kcat(ROW, "lower", ml_only=True) == 1
    measured = {**ROW, "source_category": "brenda_exact_ec_global"}
    assert scenario_kcat(measured, "lower", ml_only=True) == 10


def test_scenario_kcat_rejects_invalid_scenario():
    with pytest.raises(ValueError, match="Unsupported"):
        scenario_kcat(ROW, "random")


def test_in_place_scenario_matches_full_builder_endpoint():
    base = Model("tiny")
    a = Metabolite("a_c", compartment="c")
    b = Metabolite("b_c", compartment="c")
    uptake = Reaction("EX_a")
    uptake.bounds = (0, 10)
    uptake.add_metabolites({a: 1})
    reaction = Reaction("R1")
    reaction.bounds = (0, 1000)
    reaction.add_metabolites({a: -1, b: 1})
    reaction.gene_reaction_rule = "g1"
    biomass = Reaction("biomass")
    biomass.add_metabolites({b: -1})
    biomass.bounds = (0, 1000)
    base.add_reactions([uptake, reaction, biomass])
    base.objective = biomass
    protein = ProteinParameter("g1", 50_000.0, "sha", "ready", "test")

    def build(kcat):
        parameter = ReactionParameter(
            "R1", "forward", 1, ("g1",), kcat, 1.0, 100.0,
            ec_numbers=("1.1.1.1",),
            source_category="ml_kcat_two_model_consensus",
            selection_rule="test",
            candidate_count=2,
        )
        return EnzymeConstraintBuilder(
            base,
            {"g1": protein},
            [parameter],
            protein_pool_bound_g_gdw=0.001,
            model_id=f"ec_{kcat}",
        ).build().model

    point = build(10.0)
    rebuilt_lower = build(1.0)
    row = {
        **ROW,
        "direction": "forward",
        "enzyme_index": "1",
        "genes": "g1",
    }
    assert apply_kcat_scenario(point, [row], "lower", ml_only=True) == 1
    assert point.slim_optimize() == pytest.approx(rebuilt_lower.slim_optimize())
    coefficient = point.reactions.EC_R1_forward__E001.metabolites[
        point.metabolites.prot_g1
    ]
    assert coefficient == pytest.approx(-1 / 3600)
