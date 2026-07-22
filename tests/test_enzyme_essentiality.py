from cobra import Metabolite, Model, Reaction

from gsmm.enzyme.essentiality import (
    compare_gene_essentiality,
    single_gene_deletion_rows,
)


def _result(ratios):
    return {
        gene: {"growth": ratio, "growth_ratio": ratio, "status": "optimal"}
        for gene, ratio in ratios.items()
    }


def test_essentiality_gate_separates_resource_conditional_genes():
    base = _result({"g1": 0.0, "g2": 1.0, "g3": 1.0})
    infinite = _result({"g1": 0.0, "g2": 1.0, "g3": 1.0})
    mid = _result({"g1": 0.0, "g2": 0.005, "g3": 1.0})
    _, summary = compare_gene_essentiality(
        {"base": base, "mid": mid, "infinite_pool": infinite},
        {"base": 1.0, "mid": 0.5, "infinite_pool": 1.0},
    )
    assert summary["status"] == "PASS"
    assert summary["thresholds"]["0.01"]["resource_conditional_essential"][
        "mid"
    ] == ["g2"]


def test_essentiality_gate_fails_on_infinite_pool_topology_difference():
    base = _result({"g1": 0.0, "g2": 1.0})
    infinite = _result({"g1": 0.0, "g2": 0.0})
    _, summary = compare_gene_essentiality(
        {"base": base, "infinite_pool": infinite},
        {"base": 1.0, "infinite_pool": 1.0},
    )
    assert summary["status"] == "FAIL"
    assert summary["thresholds"]["0.01"]["base_vs_infinite_pool"][
        "infinite_pool_only"
    ] == ["g2"]


def test_essentiality_gate_rejects_and_excludes_nonoptimal_deletions():
    base = _result({"g1": 0.0, "g2": 1.0})
    infinite = _result({"g1": 0.0, "g2": 1.0})
    mid = _result({"g1": 0.0, "g2": 1.0})
    mid["g2"] = {"growth": 0.0, "growth_ratio": 0.0, "status": "time_limit"}

    _, summary = compare_gene_essentiality(
        {"base": base, "mid": mid, "infinite_pool": infinite},
        {"base": 1.0, "mid": 0.5, "infinite_pool": 1.0},
    )

    assert summary["status"] == "FAIL"
    assert summary["topology_equivalence_gate"]["all_deletion_solves_optimal"] is False
    assert summary["nonoptimal_deletions"] == {"mid": ["g2"]}
    assert summary["thresholds"]["0.01"]["resource_conditional_essential"][
        "mid"
    ] == []


def test_nonoptimal_infinite_pool_is_excluded_from_cross_scenario_differences():
    base = _result({"g1": 0.0, "g2": 0.0})
    infinite = _result({"g1": 0.0, "g2": 1.0})
    infinite["g2"] = {
        "growth": 0.0,
        "growth_ratio": 0.0,
        "status": "time_limit",
    }
    mid = _result({"g1": 0.0, "g2": 0.0})

    _, summary = compare_gene_essentiality(
        {"base": base, "mid": mid, "infinite_pool": infinite},
        {"base": 1.0, "mid": 0.5, "infinite_pool": 1.0},
    )

    comparison = summary["thresholds"]["0.01"]["base_vs_infinite_pool"]
    assert summary["status"] == "FAIL"
    assert comparison["base_only"] == []
    assert summary["thresholds"]["0.01"]["resource_conditional_essential"][
        "mid"
    ] == []


def test_nonoptimal_base_is_excluded_from_topology_difference():
    base = _result({"g1": 0.0, "g2": 1.0})
    base["g2"] = {
        "growth": 0.0,
        "growth_ratio": 0.0,
        "status": "time_limit",
    }
    infinite = _result({"g1": 0.0, "g2": 0.0})

    _, summary = compare_gene_essentiality(
        {"base": base, "infinite_pool": infinite},
        {"base": 1.0, "infinite_pool": 1.0},
    )

    comparison = summary["thresholds"]["0.01"]["base_vs_infinite_pool"]
    assert summary["status"] == "FAIL"
    assert comparison["infinite_pool_only"] == []


def test_single_gene_deletion_rows_supports_cobra_ids_column():
    model = Model("essentiality_tiny")
    substrate = Metabolite("s_c")
    product = Metabolite("p_c")
    uptake = Reaction("uptake")
    uptake.bounds = (0, 1)
    uptake.add_metabolites({substrate: 1})
    conversion = Reaction("conversion")
    conversion.add_metabolites({substrate: -1, product: 1})
    conversion.gene_reaction_rule = "g1 or g2"
    biomass = Reaction("biomass")
    biomass.add_metabolites({product: -1})
    model.add_reactions([uptake, conversion, biomass])
    model.objective = biomass

    wild_type, rows = single_gene_deletion_rows(model, processes=1)
    assert wild_type == 1
    assert set(rows) == {"g1", "g2"}
    assert rows["g1"]["growth_ratio"] == 1
