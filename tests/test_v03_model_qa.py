from __future__ import annotations

import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.qa.v03_model_qa import SCOPES  # noqa: E402


def test_v03_qa_uses_versioned_scopes_for_all_three_layers() -> None:
    assert SCOPES == {
        "full": "iHX308-GENRE-v0.3-full",
        "simulation_ready": "iHX308-GEM-v0.3-simulation-ready",
        "high_confidence": "iHX308-GEM-v0.3-high-confidence",
    }
