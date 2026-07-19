from __future__ import annotations

import sys
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.intake.v03_rnaseq import (  # noqa: E402
    _pearson_log1p,
    _salmon_meta,
    build_decoy_reference,
)


def test_log1p_tpm_correlation_is_one_for_scaled_identical_profiles() -> None:
    left = {"A1": 0.0, "A2": 1.0, "A3": 10.0}
    assert _pearson_log1p(left, left) == pytest.approx(1.0)


def test_decoy_reference_rejects_identifier_collision(tmp_path: Path) -> None:
    cds = tmp_path / "cds.fa"
    genome = tmp_path / "genome.fa"
    cds.write_text(">A1\nATGC\n", encoding="utf-8")
    genome.write_text(">A1\nATGC\n", encoding="utf-8")
    with pytest.raises(ValueError, match="collisions"):
        build_decoy_reference(cds, genome, tmp_path / "reference")


def test_salmon_mapping_rate_comes_from_original_fastq_mapping(tmp_path: Path) -> None:
    quant = tmp_path / "quant"
    (quant / "aux_info").mkdir(parents=True)
    (quant / "logs").mkdir()
    (quant / "aux_info/meta_info.json").write_text(
        json.dumps({"percent_mapped": 100.0, "detected_library_type": "IU"}),
        encoding="utf-8",
    )
    command_log = tmp_path / "salmon.stderr.txt"
    command_log.write_text(
        "deterministic: mapped 43 / 100 fragments (43.00%); quantifying from intermediate RAD\n",
        encoding="utf-8",
    )
    meta = _salmon_meta(quant, command_log)
    assert meta["mapping_rate_percent"] == 43.0
    assert meta["num_processed_fragments"] == 100
    assert meta["deterministic_rad_mapping_rate_percent"] == 100.0
