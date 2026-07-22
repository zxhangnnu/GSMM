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


def _protein(gene_id, mw=50_000.0):
    return ProteinParameter(
        gene_id=gene_id,
        molecular_weight_da=mw,
        sequence_sha256="a" * 64,
        readiness="ready",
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
