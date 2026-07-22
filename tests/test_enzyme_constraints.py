import math
from pathlib import Path

from cobra import Metabolite, Model, Reaction
from cobra.util.solver import linear_reaction_coefficients

from gsmm.enzyme.construction import (
    EnzymeConstraintBuilder,
    ProteinParameter,
    ReactionParameter,
    gpr_to_dnf,
)
from gsmm.enzyme.kinetics import BrendaDatabase, BrendaRecord
from gsmm.enzyme.pipeline import canonicalize_sbml_group_members
from gsmm.enzyme.pipeline import prepare_parameters
from gsmm.enzyme.prediction import (
    kegg_side,
    prepare_prediction_inputs,
    reaction_side,
    turnup_side,
)


def _protein(gene_id, mw=50_000.0, readiness="ready"):
    return ProteinParameter(
        gene_id=gene_id,
        molecular_weight_da=mw,
        sequence_sha256="a" * 64,
        readiness=readiness,
        readiness_reason="test",
    )


def _tiny_model(reversible=False):
    model = Model("tiny")
    a = Metabolite("a_c", name="alpha substrate", compartment="c")
    b = Metabolite("b_c", name="beta product", compartment="c")
    uptake = Reaction("EX_a")
    uptake.bounds = (0, 10)
    uptake.add_metabolites({a: 1})
    catalytic = Reaction("R1")
    catalytic.bounds = (-1000 if reversible else 0, 1000)
    catalytic.add_metabolites({a: -1, b: 1})
    catalytic.gene_reaction_rule = "(g1 and g2) or g3 or g3"
    catalytic.annotation = {"sbo": "SBO:0000176", "ec-code": "1.1.1.1"}
    biomass = Reaction("biomass")
    biomass.bounds = (0, 1000)
    biomass.add_metabolites({b: -1})
    model.add_reactions([uptake, catalytic, biomass])
    model.objective = biomass
    return model


def _parameter(direction, index, genes, kcat=10.0):
    return ReactionParameter(
        base_reaction_id="R1",
        direction=direction,
        enzyme_index=index,
        genes=genes,
        kcat_s=kcat,
        kcat_lower_s=1.0,
        kcat_upper_s=100.0,
        ec_numbers=("1.1.1.1",),
        source_category="test",
        selection_rule="test",
        candidate_count=1,
    )


def test_gpr_to_dnf_deduplicates_and_preserves_complexes():
    assert gpr_to_dnf("(g1 and g2) or g3 or g3") == (("g1", "g2"), ("g3",))


def test_explicit_full_model_shares_proteins_and_recovers_base():
    model = _tiny_model()
    params = [
        _parameter("forward", 1, ("g1", "g2")),
        _parameter("forward", 2, ("g3",)),
    ]
    proteins = {gene: _protein(gene) for gene in ("g1", "g2", "g3")}
    result = EnzymeConstraintBuilder(
        model,
        proteins,
        params,
        protein_pool_bound_g_gdw=1.0,
        model_id="ec_tiny",
    ).build()
    assert "R1" not in result.model.reactions
    assert len([r for r in result.model.reactions if r.id.startswith("EC_R1")]) == 2
    assert result.model.reactions.arm_R1_forward.bounds == (0, 1000)
    complex_reaction = result.model.reactions.get_by_id("EC_R1_forward__E001")
    assert math.isclose(complex_reaction.metabolites[result.model.metabolites.prot_g1], -1 / 36_000)
    assert math.isclose(complex_reaction.metabolites[result.model.metabolites.prot_g2], -1 / 36_000)
    with result.model:
        result.model.reactions.prot_pool_exchange.upper_bound = 1000
        assert math.isclose(result.model.slim_optimize(), model.slim_optimize(), abs_tol=1e-8)


def test_isozymes_share_original_direction_capacity():
    model = _tiny_model()
    model.reactions.EX_a.upper_bound = 20
    model.reactions.R1.upper_bound = 10
    params = [
        _parameter("forward", 1, ("g1",)),
        _parameter("forward", 2, ("g2",)),
    ]
    result = EnzymeConstraintBuilder(
        model,
        {gene: _protein(gene) for gene in ("g1", "g2")},
        params,
        protein_pool_bound_g_gdw=1000.0,
        model_id="ec_tiny_shared_capacity",
    ).build()
    assert math.isclose(model.slim_optimize(), 10.0, abs_tol=1e-8)
    assert math.isclose(result.model.slim_optimize(), 10.0, abs_tol=1e-8)
    arm = result.model.reactions.arm_R1_forward
    assert arm.bounds == (0, 10)
    assert math.isclose(
        sum(result.model.reactions.get_by_id(row["ec_reaction_id"]).flux for row in result.crosswalk),
        arm.flux,
        abs_tol=1e-8,
    )


def test_capacity_arm_preserves_nonzero_direction_lower_bound():
    model = _tiny_model()
    model.reactions.R1.bounds = (3, 10)
    result = EnzymeConstraintBuilder(
        model,
        {"g1": _protein("g1")},
        [_parameter("forward", 1, ("g1",))],
        protein_pool_bound_g_gdw=1000.0,
        model_id="ec_tiny_forced_forward",
    ).build()
    assert result.model.reactions.arm_R1_forward.bounds == (3, 10)

    reverse_model = _tiny_model(reversible=True)
    reverse_model.reactions.R1.bounds = (-10, -3)
    reverse_result = EnzymeConstraintBuilder(
        reverse_model,
        {"g1": _protein("g1")},
        [_parameter("reverse", 1, ("g1",))],
        protein_pool_bound_g_gdw=1000.0,
        model_id="ec_tiny_forced_reverse",
    ).build()
    assert reverse_result.model.reactions.arm_R1_reverse.bounds == (3, 10)


def test_reversible_reaction_is_split_by_direction_and_isozyme():
    model = _tiny_model(reversible=True)
    params = [
        _parameter(direction, index, genes)
        for direction in ("forward", "reverse")
        for index, genes in ((1, ("g1", "g2")), (2, ("g3",)))
    ]
    result = EnzymeConstraintBuilder(
        model,
        {gene: _protein(gene) for gene in ("g1", "g2", "g3")},
        params,
        protein_pool_bound_g_gdw=1.0,
        model_id="ec_tiny_reversible",
    ).build()
    assert len([r for r in result.model.reactions if r.id.startswith("EC_R1")]) == 4
    reverse = result.model.reactions.get_by_id("EC_R1_reverse__E002")
    assert reverse.metabolites[result.model.metabolites.a_c] == 1
    assert reverse.metabolites[result.model.metabolites.b_c] == -1


def test_objective_on_split_reaction_is_propagated_with_direction_sign():
    model = _tiny_model(reversible=True)
    model.objective = model.reactions.R1
    params = [
        _parameter("forward", 1, ("g1", "g2")),
        _parameter("reverse", 1, ("g1", "g2")),
    ]
    result = EnzymeConstraintBuilder(
        model,
        {gene: _protein(gene) for gene in ("g1", "g2")},
        params,
        protein_pool_bound_g_gdw=1.0,
        model_id="ec_tiny_objective",
    ).build()
    coefficients = {
        reaction.id: coefficient
        for reaction, coefficient in linear_reaction_coefficients(result.model).items()
    }
    assert coefficients["EC_R1_forward__E001"] == 1.0
    assert coefficients["EC_R1_reverse__E001"] == -1.0


def test_brenda_selection_prefers_exact_substrate_and_eukaryote():
    database = BrendaDatabase(
        [
            BrendaRecord("1.1.1.1", "alpha substrate", "x//eukaryotes;fungi//x", 4.0, "*"),
            BrendaRecord("1.1.1.1", "alpha substrate", "y//prokaryotes//y", 400.0, "*"),
            BrendaRecord("1.1.1.1", "other", "z//eukaryotes;fungi//z", 40.0, "*"),
        ]
    )
    selected = database.select(
        ["1.1.1.1"],
        ["Alpha-substrate"],
        default_value_s=10,
        default_lower_s=1,
        default_upper_s=100,
        default_category="default",
    )
    assert selected.value_s == 4.0
    assert selected.source_category == "brenda_exact_ec_substrate_eukaryote"


def test_brenda_selection_keeps_explicit_default_when_ec_missing():
    selected = BrendaDatabase([]).select(
        [],
        ["substrate"],
        default_value_s=5,
        default_lower_s=0.5,
        default_upper_s=50,
        default_category="provisional_transport_default",
    )
    assert selected.value_s == 5
    assert selected.candidate_count == 0
    assert selected.source_category == "provisional_transport_default"


def test_ml_consensus_only_replaces_biochemical_default_rows():
    model = _tiny_model()
    proteins = {gene: _protein(gene) for gene in ("g1", "g2", "g3")}
    config = {
        "kcat_defaults_s": {
            "biochemical": {"low": 1, "mid": 10, "high": 100},
            "transport": {"low": 0.5, "mid": 5, "high": 50},
        }
    }
    override = {
        "R1:forward:E002": {
            "selection_status": "selected_two_model_consensus",
            "models": "CatPred+TurNuP",
            "kcat_consensus_s": "42",
            "kcat_lower_s": "4.2",
            "kcat_upper_s": "420",
        }
    }
    parameters, _, _ = prepare_parameters(
        model, proteins, BrendaDatabase([]), config, override
    )
    assert parameters[0].source_category == "provisional_biochemical_default"
    assert parameters[1].kcat_s == 42
    assert parameters[1].source_category == "ml_kcat_correlated_two_model_consensus"

    measured, _, _ = prepare_parameters(
        model,
        proteins,
        BrendaDatabase(
            [BrendaRecord("1.1.1.1", "alpha substrate", "x//eukaryotes//x", 7, "*")]
        ),
        config,
        {
            "R1:forward:E001": {
                "selection_status": "selected_single_model",
                "models": "CatPred",
                "kcat_consensus_s": "99",
                "kcat_lower_s": "9",
                "kcat_upper_s": "999",
            }
        },
    )
    assert measured[0].kcat_s == 7
    assert measured[0].source_category == "brenda_exact_ec_substrate_eukaryote"


def test_gpr_preservation_policy_retains_low_readiness_isozyme():
    model = _tiny_model()
    proteins = {
        "g1": _protein("g1"),
        "g2": _protein("g2"),
        "g3": _protein("g3", readiness="blocked"),
    }
    config = {
        "gpr_branch_policy": "retain_all_accepted_branches",
        "kcat_defaults_s": {
            "biochemical": {"low": 1, "mid": 10, "high": 100},
            "transport": {"low": 0.5, "mid": 5, "high": 50},
        },
    }
    parameters, readiness, _ = prepare_parameters(
        model, proteins, BrendaDatabase([]), config
    )
    assert [parameter.genes for parameter in parameters] == [
        ("g1", "g2"),
        ("g3",),
    ]
    assert next(row for row in readiness if row["reaction_id"] == "R1")[
        "parameterisation_status"
    ] == "provisional"

    result = EnzymeConstraintBuilder(
        model,
        proteins,
        parameters,
        protein_pool_bound_g_gdw=1000,
        model_id="ec_tiny_preserved",
    ).build()
    result.model.genes.g3.knock_out()
    assert result.model.slim_optimize() > 0


def test_gpr_preservation_policy_retains_whole_reaction_if_sequence_missing():
    model = _tiny_model()
    proteins = {"g1": _protein("g1"), "g2": _protein("g2")}
    config = {
        "gpr_branch_policy": "retain_all_accepted_branches",
        "kcat_defaults_s": {
            "biochemical": {"low": 1, "mid": 10, "high": 100},
            "transport": {"low": 0.5, "mid": 5, "high": 50},
        },
    }
    parameters, readiness, _ = prepare_parameters(
        model, proteins, BrendaDatabase([]), config
    )
    assert parameters == []
    row = next(row for row in readiness if row["reaction_id"] == "R1")
    assert row["parameterisation_status"] == "blocked"
    assert row["reason"] == (
        "whole_reaction_retained_missing_sequence_no_partial_gpr_pruning"
    )


def test_ml_consensus_matches_stable_reaction_direction_gene_branch_key():
    model = _tiny_model()
    proteins = {
        "g1": _protein("g1"),
        "g2": _protein("g2"),
        "g3": _protein("g3", readiness="blocked"),
    }
    config = {
        "gpr_branch_policy": "retain_all_accepted_branches",
        "kcat_defaults_s": {
            "biochemical": {"low": 1, "mid": 10, "high": 100},
            "transport": {"low": 0.5, "mid": 5, "high": 50},
        },
    }
    override = {
        "historical:index": {
            "prediction_id": "R1:forward:E001",
            "base_reaction_id": "R1",
            "direction": "forward",
            "genes": "g3",
            "selection_status": "selected_single_model",
            "models": "CatPred",
            "kcat_consensus_s": "42",
            "kcat_lower_s": "4.2",
            "kcat_upper_s": "420",
        }
    }
    parameters, _, _ = prepare_parameters(
        model, proteins, BrendaDatabase([]), config, override
    )
    assert parameters[0].genes == ("g1", "g2")
    assert parameters[0].kcat_s == 10
    assert parameters[1].genes == ("g3",)
    assert parameters[1].kcat_s == 42


def test_gpr_preservation_policy_rejects_position_only_ml_fallback():
    model = _tiny_model()
    proteins = {gene: _protein(gene) for gene in ("g1", "g2", "g3")}
    config = {
        "gpr_branch_policy": "retain_all_accepted_branches",
        "kcat_defaults_s": {
            "biochemical": {"low": 1, "mid": 10, "high": 100},
            "transport": {"low": 0.5, "mid": 5, "high": 50},
        },
    }
    position_only_override = {
        "R1:forward:E002": {
            "selection_status": "selected_single_model",
            "models": "CatPred",
            "kcat_consensus_s": "42",
            "kcat_lower_s": "4.2",
            "kcat_upper_s": "420",
        }
    }

    parameters, _, _ = prepare_parameters(
        model,
        proteins,
        BrendaDatabase([]),
        config,
        position_only_override,
    )

    assert [parameter.kcat_s for parameter in parameters] == [10, 10]
    assert all(
        parameter.source_category == "provisional_biochemical_default"
        for parameter in parameters
    )


def test_turnup_side_falls_back_to_inchi_when_packaged_kegg_is_missing():
    metabolite = Metabolite("a_c")
    metabolite.annotation = {
        "kegg.compound": "C00662",
        "inchi": "InChI=1S/H2O/h1H2",
    }
    representation, reason = turnup_side((metabolite,), frozenset({"C00001"}))
    assert representation == "InChI=1S/H2O/h1H2"
    assert reason == "complete"


def test_sbml_group_canonicalization_sorts_member_references(tmp_path: Path):
    import libsbml

    document = libsbml.SBMLDocument(3, 1)
    document.enablePackage(
        "http://www.sbml.org/sbml/level3/version1/groups/version1",
        "groups",
        True,
    )
    model = document.createModel()
    model.setId("group_test")
    plugin = model.getPlugin("groups")
    group = plugin.createGroup()
    group.setId("Protein")
    group.setKind("classification")
    for reference in ("M_prot_z", "M_prot_a", "M_prot_m"):
        group.createMember().setIdRef(reference)
    path = tmp_path / "group.xml"
    assert libsbml.writeSBMLToFile(document, str(path)) == 1

    canonicalize_sbml_group_members(path)
    reread = libsbml.readSBMLFromFile(str(path))
    members = reread.getModel().getPlugin("groups").getGroup(0).getListOfMembers()
    assert [member.getIdRef() for member in members] == [
        "M_prot_a",
        "M_prot_m",
        "M_prot_z",
    ]


def test_prediction_reaction_sides_and_kegg_representations_are_directional():
    model = _tiny_model(reversible=True)
    reaction = model.reactions.R1
    model.metabolites.a_c.annotation["kegg.compound"] = "C00031"
    model.metabolites.b_c.annotation["kegg.compound"] = "C00022"
    forward_substrates = reaction_side(reaction, "forward", substrates=True)
    reverse_substrates = reaction_side(reaction, "reverse", substrates=True)
    assert [met.id for met in forward_substrates] == ["a_c"]
    assert [met.id for met in reverse_substrates] == ["b_c"]
    assert kegg_side(forward_substrates) == ("C00031", "complete")
    assert kegg_side(reverse_substrates) == ("C00022", "complete")


def test_prediction_applicability_retains_sequence_and_chemical_hashes(monkeypatch):
    monkeypatch.setattr(
        "gsmm.enzyme.prediction.smiles_side",
        lambda metabolites: ("O", "complete"),
    )
    model = _tiny_model()
    model.metabolites.a_c.annotation.update(
        {"kegg.compound": "C00031", "inchi": "InChI=1S/H2O/h1H2"}
    )
    model.metabolites.b_c.annotation.update(
        {"kegg.compound": "C00022", "inchi": "InChI=1S/H2O/h1H2"}
    )
    catpred, turnup, applicability = prepare_prediction_inputs(
        model,
        [
            {
                "source_category": "provisional_biochemical_default",
                "base_reaction_id": "R1",
                "direction": "forward",
                "enzyme_index": "1",
                "genes": "g1",
            }
        ],
        {"g1": "ACDEFGHIK"},
        frozenset({"C00031", "C00022"}),
    )
    assert applicability[0]["sequence_sha256"] == catpred[0]["sequence_sha256"]
    assert (
        applicability[0]["catpred_chemical_input_sha256"]
        == catpred[0]["chemical_input_sha256"]
    )
    assert (
        applicability[0]["turnup_chemical_input_sha256"]
        == turnup[0]["chemical_input_sha256"]
    )
    assert "sequence" not in applicability[0]
