from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.reaction_mapping.chemistry import (
    StoichiometricTerm,
    build_modelseed_compound_alias_index,
    canonical_compartment_signature,
    canonical_neutral_signature,
    match_core_stoichiometry,
    parse_template_chemistry_signature,
)


def test_neutral_signature_is_orientation_and_scale_independent() -> None:
    first = canonical_neutral_signature([(-1, "a"), (2, "b")])
    second = canonical_neutral_signature([(2, "a"), (-4, "b")])
    assert first == second
    assert first == (("a", Fraction(-1)), ("b", Fraction(2)))


def test_compartment_signature_prevents_transport_cancellation() -> None:
    transport = [(-1, "glc", "c"), (1, "glc", "e")]
    assert canonical_neutral_signature(transport) == ()
    assert canonical_compartment_signature(transport) == (
        ("glc", "c", Fraction(-1)),
        ("glc", "e", Fraction(1)),
    )


def test_template_signature_parser_retains_exact_terms_and_compartments() -> None:
    parsed = parse_template_chemistry_signature(
        "-0.5*C00001@c;1*C00014@c;2*C00109@e"
    )
    assert parsed == (
        StoichiometricTerm(Fraction(-1, 2), "C00001", "c"),
        StoichiometricTerm(Fraction(1), "C00014", "c"),
        StoichiometricTerm(Fraction(2), "C00109", "e"),
    )
    with pytest.raises(ValueError, match="Invalid template chemistry token"):
        parse_template_chemistry_signature("C00001")


def test_modelseed_alias_index_is_exact_and_never_uses_names() -> None:
    rows = [
        {
            "id": "cpd00001",
            "name": "Water",
            "abbreviation": "h2o",
            "aliases": (
                "Name: WATER; aqua|BiGG: h2o|ChEBI: 15377; CHEBI:29375|"
                "KEGG: C00001; C01328"
            ),
        },
        {
            "id": "cpd99999",
            "name": "Not water",
            "abbreviation": "water",
            "aliases": "KEGG: C99999|BiGG: Water",
        },
    ]
    index = build_modelseed_compound_alias_index(rows)
    assert index.lookup("KEGG", "c00001") == frozenset({"cpd00001"})
    assert index.lookup("ChEBI", "15377") == frozenset({"cpd00001"})
    assert index.lookup("ChEBI", "CHEBI:29375") == frozenset({"cpd00001"})
    assert index.lookup("BiGG", "h2o") == frozenset({"cpd00001"})
    assert index.lookup("BiGG", "H2O") == frozenset()
    assert index.lookup("BiGG", "Water") == frozenset({"cpd99999"})
    assert index.lookup("BiGG", "water") == frozenset()


def test_alias_index_preserves_ambiguity_instead_of_guessing() -> None:
    index = build_modelseed_compound_alias_index([
        {"id": "cpd1", "aliases": "KEGG: C00001"},
        {"id": "cpd2", "aliases": "KEGG: C00001"},
    ])
    assert index.lookup("kegg", "C00001") == frozenset({"cpd1", "cpd2"})
    assert index.unique("kegg", "C00001") is None
    with pytest.raises(ValueError, match="Unsupported"):
        index.lookup("name", "water")


def test_core_match_ignores_proton_water_but_retains_full_candidate() -> None:
    template = [(-1, "a"), (1, "b"), (1, "C00080")]
    candidate = [
        (-2, "a"),
        (2, "b"),
        (2, "cpd00067"),
        (-1, "cpd00001"),
    ]
    result = match_core_stoichiometry(template, candidate)
    assert result.exact
    assert len(result.candidate_terms) == 4
    assert result.candidate_full_signature != result.candidate_core_signature
    assert {term.compound_id for term in result.candidate_terms} == {
        "a", "b", "cpd00067", "cpd00001",
    }


def test_core_match_requires_exact_non_currency_stoichiometry() -> None:
    result = match_core_stoichiometry(
        [(-1, "a"), (1, "b"), (1, "C00080")],
        [(-1, "a"), (2, "b"), (1, "cpd00067")],
    )
    assert not result.exact
    assert not match_core_stoichiometry(
        [(-1, "C00001"), (1, "C00080")],
        [(-1, "cpd00001"), (1, "cpd00067")],
    ).exact


def test_compartment_aware_core_match_distinguishes_transport_topology() -> None:
    template = [(-1, "a", "c"), (1, "a", "e")]
    correct = [(-2, "a", "c"), (2, "a", "e")]
    wrong = [(-1, "a", "c"), (1, "a", "m")]
    assert match_core_stoichiometry(
        template, correct, compartment_aware=True
    ).exact
    assert not match_core_stoichiometry(
        template, wrong, compartment_aware=True
    ).exact
