from __future__ import annotations

from pathlib import Path

from gsmm.gpr.multimodel import (
    ReactionTemplate,
    boolean_profile,
    crosswalk_reaction_clusters,
    extract_gpr_genes,
    normalize_metabolite_id,
    parse_sbml_templates,
)


def reaction(model: str, identifier: str, **overrides: object) -> ReactionTemplate:
    values: dict[str, object] = {
        "model_id": model,
        "reaction_id": identifier,
        "reaction_name": identifier,
        "reversible": False,
        "compartments": ("c",),
        "gpr": "G1",
        "genes": ("G1",),
        "boolean_profile": "single:leaves=1",
        "kegg_reactions": (),
        "ec_numbers": (),
        "metanetx_reactions": (),
        "bigg_reactions": (),
        "biocyc_reactions": (),
        "chemistry_signature": "-1*A;1*B",
        "compartmented_signature": "-1*A@c;1*B@c",
        "identifier_signature": "-1*a;1*b",
        "compartmented_identifier_signature": "-1*a@c;1*b@c",
        "metabolite_count": 2,
    }
    values.update(overrides)
    return ReactionTemplate(**values)  # type: ignore[arg-type]


def test_gene_parser_handles_missing_space_before_or() -> None:
    rule = "(A and B)or (A and C)"
    assert extract_gpr_genes(rule) == ("A", "B", "C")
    assert boolean_profile(rule) == "mixed:leaves=3"


def test_sbml_escape_and_compartment_normalization() -> None:
    assert normalize_metabolite_id("M_atp__91__c__93__") == ("atp", "c")
    assert normalize_metabolite_id("M_atp_c") == ("atp", "c")


def test_crosswalk_uses_exact_chemistry_but_never_ec_only() -> None:
    first = reaction("m1", "R1", ec_numbers=("1.2.3.4",))
    second = reaction("m2", "R2", ec_numbers=("1.2.3.4",))
    third = reaction(
        "m3", "R3", ec_numbers=("1.2.3.4",),
        chemistry_signature="-1*C;1*D", compartmented_signature="-1*C@c;1*D@c",
        identifier_signature="-1*c;1*d", compartmented_identifier_signature="-1*c@c;1*d@c",
    )
    mapping, summaries = crosswalk_reaction_clusters((first, second, third))
    assert mapping[first.key] == mapping[second.key]
    assert mapping[first.key] != mapping[third.key]
    assert "exact_chemistry" in summaries[mapping[first.key]]["crosswalk_bases"]


def test_level2_notes_and_level3_fbc_rules_parse_to_same_genes(tmp_path: Path) -> None:
    level2 = tmp_path / "l2.xml"
    level2.write_text(
        """<?xml version='1.0'?>
<sbml xmlns='http://www.sbml.org/sbml/level2' level='2' version='1'><model>
<listOfSpecies><species id='M_a_c' compartment='c'/><species id='M_b_c' compartment='c'/></listOfSpecies>
<listOfReactions><reaction id='R_RXN1' name='x' reversible='false'><notes><body xmlns='http://www.w3.org/1999/xhtml'><p>GENE_ASSOCIATION: (A and B) or C</p><p>EC Number: 1.2.3.4</p></body></notes><listOfReactants><speciesReference species='M_a_c' stoichiometry='1'/></listOfReactants><listOfProducts><speciesReference species='M_b_c' stoichiometry='1'/></listOfProducts></reaction></listOfReactions>
</model></sbml>""",
        encoding="utf-8",
    )
    level3 = tmp_path / "l3.xml"
    level3.write_text(
        """<?xml version='1.0'?>
<sbml xmlns='http://www.sbml.org/sbml/level3/version1/core' xmlns:fbc='http://www.sbml.org/sbml/level3/version1/fbc/version2' level='3' version='1'><model>
<listOfSpecies><species id='M_a__91__c__93__' compartment='c'/><species id='M_b__91__c__93__' compartment='c'/></listOfSpecies>
<listOfReactions><reaction id='RXN1' name='x' reversible='false'><listOfReactants><speciesReference species='M_a__91__c__93__' stoichiometry='1'/></listOfReactants><listOfProducts><speciesReference species='M_b__91__c__93__' stoichiometry='1'/></listOfProducts><fbc:geneProductAssociation><fbc:or><fbc:and><fbc:geneProductRef fbc:geneProduct='G_A'/><fbc:geneProductRef fbc:geneProduct='G_B'/></fbc:and><fbc:geneProductRef fbc:geneProduct='G_C'/></fbc:or></fbc:geneProductAssociation></reaction></listOfReactions>
<fbc:listOfGeneProducts><fbc:geneProduct fbc:id='G_A' fbc:label='A'/><fbc:geneProduct fbc:id='G_B' fbc:label='B'/><fbc:geneProduct fbc:id='G_C' fbc:label='C'/></fbc:listOfGeneProducts>
</model></sbml>""",
        encoding="utf-8",
    )
    l2 = parse_sbml_templates(level2, "l2").reactions[0]
    l3 = parse_sbml_templates(level3, "l3").reactions[0]
    assert l2.reaction_id == l3.reaction_id == "RXN1"
    assert l2.genes == l3.genes == ("A", "B", "C")
    assert l3.gpr == "(A and B) or C"
    assert l2.chemistry_signature == l3.chemistry_signature
    assert l2.ec_numbers == ("1.2.3.4",)


def test_actual_reference_model_gpr_inventory_matches_received_files() -> None:
    model_dir = Path(__file__).resolve().parents[1] / "data/external/hx308/reference_models/models"
    expected = {
        "iVS1191.xml": (2095, 1630, 0),
        "iCS1079.xml": (1610, 1211, 0),
        "iCY1170_DHA.xml": (1769, 1463, 3),
    }
    for filename, (reaction_count, gpr_count, species_without_id) in expected.items():
        audit = parse_sbml_templates(model_dir / filename, filename.removesuffix(".xml"))
        assert len(audit.reactions) == reaction_count
        assert sum(bool(reaction.gpr) for reaction in audit.reactions) == gpr_count
        assert audit.species_without_id == species_without_id
