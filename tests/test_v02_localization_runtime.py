from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build import v02_localization_runtime as runtime  # noqa: E402


def test_tool_environment_map_is_portable_and_does_not_expose_restricted_paths() -> None:
    path = ROOT / "config/hx308_v02_localization_tool_envs.tsv"
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["tool_id"] for row in rows} == {"deeploc", "targetp", "signalp"}
    assert len({row["environment_id"] for row in rows}) == 3
    for row in rows:
        assert row["runtime_root_variable"] == runtime.RUNTIME_ENV
        assert "${GSMM_LICENSED_LOCALIZATION_RUNTIME}" in row["executable_template"]
        assert "/data/" not in row["executable_template"]
        assert len(row["package_archive_sha256"]) == 64
        assert len(row["license_sha256"]) == 64
        int(row["package_archive_sha256"], 16)
        int(row["license_sha256"], 16)


def test_resolve_runtime_requires_an_external_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repository = tmp_path / "repository"
    repository.mkdir()
    outside = tmp_path / "licensed-runtime"
    outside.mkdir()
    monkeypatch.setenv(runtime.RUNTIME_ENV, str(outside))
    assert runtime.resolve_runtime(repository) == outside.resolve()
    with pytest.raises(ValueError, match="outside"):
        runtime.resolve_runtime(repository, repository)


def test_prepare_batches_respects_limit_and_hashes_inputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repository = tmp_path / "repository"
    source = repository / "frozen.fasta"
    source.parent.mkdir()
    source.write_text(">A1\nAAAA\n>A2\nCC\n>A3\nDDD\n", encoding="utf-8")
    licensed = tmp_path / "licensed"
    licensed.mkdir()
    monkeypatch.setattr(runtime, "INPUT_FASTA", Path("frozen.fasta"))
    monkeypatch.setitem(
        runtime.TOOL_SPECS,
        "targetp",
        runtime.ToolSpec("targetp", "test-env", 2, "summary.targetp2"),
    )
    records = [
        {"gene_id": "A1", "sequence": "AAAA"},
        {"gene_id": "A2", "sequence": "CC"},
        {"gene_id": "A3", "sequence": "DDD"},
    ]
    manifest = runtime.prepare_batches(repository, licensed, "targetp", records)
    assert manifest["protein_count"] == 3
    assert [row["protein_count"] for row in manifest["batches"]] == [2, 1]
    assert manifest["input_fasta_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()
    saved = json.loads(
        (licensed / "inputs/targetp/batch_manifest.json").read_text(encoding="utf-8")
    )
    assert saved == manifest
    for row in saved["batches"]:
        batch = Path(row["path"])
        assert runtime.sha256(batch) == row["sha256"]
        assert batch.stat().st_mode & 0o077 == 0


def test_deeploc_and_signalp_commands_reuse_default_cuda(tmp_path: Path) -> None:
    deeploc, deep_env = runtime._deeploc_command(
        tmp_path, tmp_path / "input.fasta", tmp_path / "output", "Fast"
    )
    signalp, signal_env = runtime._signalp_command(
        tmp_path, tmp_path / "input.fasta", tmp_path / "output"
    )
    assert deeploc[-2:] == ["--device", "cuda"]
    assert deep_env["TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"] == "1"
    assert "CUDA_HOME" not in deep_env
    assert signalp[1:4] == ["-c", "from signalp import predict; predict()", "--fastafile"]
    assert "CUDA_HOME" not in signal_env


def test_prediction_count_ignores_tool_headers(tmp_path: Path) -> None:
    summary = tmp_path / "summary.tsv"
    summary.write_text("# run\n# ID\tPrediction\nA1\tSP\nA2\tOTHER\n", encoding="utf-8")
    csv_path = tmp_path / "results.csv"
    csv_path.write_text("Protein_ID,Localizations\nA1,Cytoplasm\nA2,Nucleus\n", encoding="utf-8")
    assert runtime._prediction_count("targetp", summary) == 2
    assert runtime._prediction_count("signalp-fast", summary) == 2
    assert runtime._prediction_count("deeploc-fast", csv_path) == 2


def test_normalizers_preserve_probabilities_and_middle_segments(tmp_path: Path) -> None:
    targetp = tmp_path / "targetp.tsv"
    targetp.write_text(
        "# TargetP-2.0\n# ID\tPrediction\tnoTP\tSP\tmTP\tCS Position\n"
        "A1\tmTP\t0.01\t0.02\t0.97\tCS pos: 30-31. Pr: 0.5\n",
        encoding="utf-8",
    )
    target_row = runtime._normalize_targetp(targetp, "001", "raw:t", "a" * 64)[0]
    assert json.loads(target_row["probabilities_json"]) == {
        "SP": 0.02, "mTP": 0.97, "noTP": 0.01
    }
    assert target_row["cleavage_site"] == "30-31"

    deeploc = tmp_path / "results.csv"
    deeploc.write_text(
        "Protein_ID,Localizations,Signals,Membrane types,Cytoplasm,Nucleus,Extracellular,"
        "Cell membrane,Mitochondrion,Plastid,Endoplasmic reticulum,Lysosome/Vacuole,"
        "Golgi apparatus,Peroxisome,Peripheral,Transmembrane,Lipid anchor,Soluble\n"
        "A1,Cytoplasm,Peroxisomal targeting signal,Soluble,0.9,0.1,0.1,0.1,0.1,0.1,"
        "0.1,0.1,0.1,0.7,0.1,0.1,0.1,0.9\n",
        encoding="utf-8",
    )
    deep_row = runtime._normalize_deeploc(
        deeploc, "001", "raw:d", "b" * 64,
        {"A1": {"protein_length": "2000"}}, accurate=False,
    )[0]
    assert deep_row["input_truncated"] == "true"
    assert deep_row["input_length"] == "1022"
    assert deep_row["input_segments"] == "1-511;1490-2000"
    assert deep_row["membrane_type"] == "Soluble"
    assert len(json.loads(deep_row["probabilities_json"])) == 14
