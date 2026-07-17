from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.reaction_mapping.external_chemistry import balance_reaction, parse_formula  # noqa: E402


def test_formula_parser_rejects_generic_and_parses_elements():
    assert parse_formula("C6H12O6") == {"C": 6.0, "H": 12.0, "O": 6.0}
    assert parse_formula("C6H5O6R3") is None


def test_balance_uses_formula_and_charge():
    compounds = {
        "a": {"formula": "H2", "charge": "0"},
        "b": {"formula": "H", "charge": "0"},
    }
    reaction = {"stoichiometry": '-1:a:0:"a";2:b:0:"b"'}
    assert balance_reaction(reaction, compounds) == ("balanced", "balanced", [])
