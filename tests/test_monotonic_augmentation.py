from __future__ import annotations

from cobra import Metabolite, Model, Reaction

from gsmm.model_build.monotonic_augmentation import (
    ADMITTED_REACTION_ID,
    DEFERRED_REACTION_IDS,
    EXPECTED_CORE_COUNTS,
    METABOLITE_ANNOTATION_KEYS,
    _add_admitted_g6pd,
    _propagate_unique_exact_xrefs,
)


def test_monotonic_contract_constants() -> None:
    assert EXPECTED_CORE_COUNTS == {
        "reactions": 3015,
        "metabolites": 2576,
        "genes": 1648,
    }
    assert ADMITTED_REACTION_ID == "HX308_R00835_c"
    assert DEFERRED_REACTION_IDS == ("HX308_R03947_c", "HX308_R02335_c")


def test_annotation_namespaces_are_memote_recognized() -> None:
    assert "kegg.compound" in METABOLITE_ANNOTATION_KEYS
    assert "metanetx.chemical" in METABOLITE_ANNOTATION_KEYS
    assert all(not key.startswith("hx308.") for key in METABOLITE_ANNOTATION_KEYS)


def _metabolite(
    identifier: str,
    *,
    compartment: str,
    formula: str,
    charge: int,
    annotation: dict[str, str],
) -> Metabolite:
    metabolite = Metabolite(
        identifier,
        compartment=compartment,
        formula=formula,
        charge=charge,
    )
    metabolite.annotation = annotation
    return metabolite


def test_propagation_requires_unique_exact_metabolite_context() -> None:
    model = Model("target")
    exact = _metabolite(
        "target_exact",
        compartment="c",
        formula="C6H12O6",
        charge=0,
        annotation={"kegg.compound": "C00031"},
    )
    wrong_compartment = _metabolite(
        "target_wrong_compartment",
        compartment="m",
        formula="C6H12O6",
        charge=0,
        annotation={"kegg.compound": "C00031"},
    )
    wrong_formula = _metabolite(
        "target_wrong_formula",
        compartment="c",
        formula="C6H10O6",
        charge=0,
        annotation={"kegg.compound": "C00031"},
    )
    model.add_metabolites([exact, wrong_compartment, wrong_formula])

    reference = Model("reference")
    source = _metabolite(
        "reference_exact",
        compartment="c",
        formula="C6H12O6",
        charge=0,
        annotation={
            "kegg.compound": "C00031",
            "metanetx.chemical": "MNXM41",
        },
    )
    reference.add_metabolites([source])

    ledger = _propagate_unique_exact_xrefs(model, reference)

    assert exact.annotation["metanetx.chemical"] == "MNXM41"
    assert "metanetx.chemical" not in wrong_compartment.annotation
    assert "metanetx.chemical" not in wrong_formula.annotation
    assert len(ledger) == 1
    assert ledger[0]["entity_id"] == "target_exact"


def test_reaction_xrefs_are_never_propagated_from_identifier_only() -> None:
    model = Model("target")
    target_metabolite = _metabolite(
        "s_c",
        compartment="c",
        formula="C",
        charge=0,
        annotation={"kegg.compound": "C00001"},
    )
    target_reaction = Reaction("transport")
    target_reaction.add_metabolites({target_metabolite: -1})
    target_reaction.annotation = {"kegg.reaction": "R00001"}
    model.add_reactions([target_reaction])

    reference = Model("reference")
    reference_metabolite = _metabolite(
        "s_e",
        compartment="e",
        formula="C",
        charge=0,
        annotation={"kegg.compound": "C00001"},
    )
    exchange = Reaction("exchange")
    exchange.add_metabolites({reference_metabolite: -1})
    exchange.annotation = {
        "kegg.reaction": "R00001",
        "bigg.reaction": "EX_s_e",
    }
    reference.add_reactions([exchange])

    ledger = _propagate_unique_exact_xrefs(model, reference)

    assert "bigg.reaction" not in target_reaction.annotation
    assert all(row["entity_type"] == "metabolite" for row in ledger)


def test_admitted_g6pd_has_corrected_gpr_and_is_balanced() -> None:
    model = Model("g6pd")
    metabolites = {
        "ms_cpd00079[c]": ("C6H11O9P", -2),
        "nadp[c]": ("C21H25N7O17P3", -3),
        "d6pgl[c]": ("C6H9O9P", -2),
        "h[c]": ("H", 1),
        "nadph[c]": ("C21H26N7O17P3", -4),
    }
    model.add_metabolites(
        [
            _metabolite(
                identifier,
                compartment="c",
                formula=formula,
                charge=charge,
                annotation={},
            )
            for identifier, (formula, charge) in metabolites.items()
        ]
    )

    _add_admitted_g6pd(model)

    reaction = model.reactions.get_by_id(ADMITTED_REACTION_ID)
    assert reaction.gene_reaction_rule == "A6492"
    assert "A5580" not in reaction.gene_reaction_rule
    assert reaction.bounds == (0.0, 1000.0)
    assert reaction.check_mass_balance() == {}
