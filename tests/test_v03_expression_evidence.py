from __future__ import annotations

import ast
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.qa.v03_expression_evidence import _numeric_gpr  # noqa: E402


def test_numeric_gpr_uses_min_for_and_max_for_or() -> None:
    node = ast.parse("A1 and (A2 or A3)", mode="eval").body
    assert _numeric_gpr(node, {"A1": 3.0, "A2": 2.0, "A3": 5.0}) == 3.0


def test_numeric_gpr_empty_rule_returns_none() -> None:
    assert _numeric_gpr(None, {}) is None
