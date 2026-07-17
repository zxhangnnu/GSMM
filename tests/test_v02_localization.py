from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_localization import (  # noqa: E402
    MODERN_TOOLS,
    PROTEIN_COUNT,
    build_conflicts,
    build_localization_bundle,
    build_unrun_rows,
    load_conflict_rules,
    load_run_policy,
    load_status_crosswalk,
    read_tsv,
)


def test_run_policy_uses_one_canonical_status_mapping() -> None:
    crosswalk = load_status_crosswalk(ROOT / "config/hx308_v02_status_crosswalk.tsv")
    policy = load_run_policy(
        ROOT / "config/hx308_v02_localization_runs.tsv", crosswalk
    )

    assert set(policy) == {"deeploc", "targetp", "signalp", "wolfpsort", "tmbed"}
    for tool in MODERN_TOOLS:
        canonical = crosswalk[policy[tool]["raw_status"]]
        assert canonical["source_run_status"] == "not_run_unlicensed"
        assert canonical["observation_status"] == "not_applicable"
        assert canonical["available_for_scoring"] == "false"
        assert policy[tool]["authorized_for_local_run"] == "false"
    for tool in ("wolfpsort", "tmbed"):
        canonical = crosswalk[policy[tool]["raw_status"]]
        assert canonical["source_run_status"] == "completed"
        assert canonical["observation_status"] == "call"


def test_unrun_ledger_does_not_fabricate_predictions_or_truncation() -> None:
    crosswalk = load_status_crosswalk(ROOT / "config/hx308_v02_status_crosswalk.tsv")
    policy = load_run_policy(
        ROOT / "config/hx308_v02_localization_runs.tsv", crosswalk
    )["deeploc"]
    topology = [
        {"gene_id": "A1", "protein_length": "1022", "sequence_sha256": "a" * 64},
        {"gene_id": "A2", "protein_length": "4001", "sequence_sha256": "b" * 64},
    ]

    rows = build_unrun_rows(topology, policy, crosswalk[policy["raw_status"]])

    assert rows[0]["would_truncate_fast"] == "false"
    assert rows[1]["would_truncate_fast"] == "true"
    assert rows[1]["would_truncate_slow"] == "true"
    assert all(row["input_truncated"] == "false" for row in rows)
    assert all(row["prediction_label"] == "" for row in rows)
    assert all(row["probabilities_json"] == "" for row in rows)
    assert all(row["raw_output_sha256"] == "" for row in rows)


def test_conflict_rules_keep_reviewable_and_conflicting_states_separate() -> None:
    base = {
        "wolf_primary_score": "12",
        "tmbed_signal_peptide": "false",
        "tmbed_any_tm": "true",
        "tmbed_multipass": "true",
    }
    topology = [
        {"gene_id": "A1", "wolf_primary_compartment": "extracellular", **base},
        {
            "gene_id": "A2",
            "wolf_primary_compartment": "plasma_membrane",
            **{
                **base,
                "tmbed_any_tm": "false",
                "tmbed_multipass": "false",
            },
        },
    ]
    conflicts = build_conflicts(
        topology,
        load_conflict_rules(
            ROOT / "config/hx308_v02_localization_conflict_rules.tsv"
        ),
    )
    by_id = {row["conflict_id"]: row for row in conflicts}

    assert by_id["LOC001:A1"]["conflict_status"] == "conflict"
    assert by_id["LOC003:A2"]["conflict_status"] == "review_required"
    assert all(row["modern_tool_confirmation_status"] == "not_run_unlicensed" for row in conflicts)


def test_output_outside_reports_tree_is_rejected_diagnostically(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="must be inside"):
        build_localization_bundle(ROOT, tmp_path / "outside")

    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/build_hx308_v02_localization.py"),
            "--output",
            str(tmp_path / "outside-cli"),
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 2
    assert result.stderr.startswith("ERROR: Localization output must be inside")
    assert "Traceback" not in result.stderr


def test_tracked_localization_bundle_has_complete_nonfabricated_coverage() -> None:
    report = ROOT / "reports/hx308-v02-localization"
    manifest = json.loads(
        (report / "localization_manifest.json").read_text(encoding="utf-8")
    )
    expected_counts = {
        "conflict_proteins": 332,
        "conflict_rows": 333,
        "conflicts_by_rule": {
            "LOC001": 66,
            "LOC002": 106,
            "LOC003": 97,
            "LOC004": 36,
            "LOC005": 28,
        },
        "deeploc_fast_middle_truncation_required": 1023,
        "deeploc_rows": 9326,
        "deeploc_slow_middle_truncation_required": 33,
        "modern_not_run_unlicensed_rows": 27978,
        "protein_count": 9326,
        "review_queue_proteins": 3111,
        "signalp_rows": 9326,
        "targetp_rows": 9326,
        "tmbed_any_tm": 1855,
        "tmbed_completed_rows": 9326,
        "tmbed_multipass": 1430,
        "tmbed_signal_peptides": 471,
        "wolf_completed_rows": 9326,
    }
    assert manifest["qa_status"] == "PASS_WITH_DECLARED_UNLICENSED_GAPS"
    assert manifest["counts"] == expected_counts

    expected_ids: set[str] | None = None
    for tool in MODERN_TOOLS:
        rows = read_tsv(report / f"{tool}_raw.tsv")
        assert len(rows) == PROTEIN_COUNT
        ids = {row["gene_id"] for row in rows}
        assert len(ids) == PROTEIN_COUNT
        expected_ids = ids if expected_ids is None else expected_ids
        assert ids == expected_ids
        assert {row["source_run_status"] for row in rows} == {"not_run_unlicensed"}
        assert {row["observation_status"] for row in rows} == {"not_applicable"}
        assert {row["available_for_scoring"] for row in rows} == {"false"}
        assert {row["executed"] for row in rows} == {"false"}
        assert not any(row["prediction_label"] for row in rows)
        assert not any(row["raw_output_sha256"] for row in rows)

    consensus = read_tsv(report / "localization_consensus.tsv")
    assert len(consensus) == PROTEIN_COUNT
    assert {row["gene_id"] for row in consensus} == expected_ids
    assert {row["deeploc_source_run_status"] for row in consensus} == {
        "not_run_unlicensed"
    }
    assert {row["wolf_source_run_status"] for row in consensus} == {"completed"}
    assert {row["tmbed_source_run_status"] for row in consensus} == {"completed"}
    assert {row["compartment_consensus_status"] for row in consensus} == {
        "provisional_single_source"
    }
    assert all(row["authorization_gaps"] == "deeploc;targetp;signalp" for row in consensus)

    conflicts = read_tsv(report / "localization_conflicts.tsv")
    assert len({row["conflict_id"] for row in conflicts}) == len(conflicts) == 333
    queue = read_tsv(report / "localization_review_queue.tsv")
    queue_ids = {row["gene_id"] for row in queue}
    assert {"A1117", "A1592", "A1593"}.issubset(queue_ids)
    assert {row["gene_id"] for row in conflicts}.issubset(queue_ids)
    assert {
        row["gene_id"] for row in consensus if row["tmbed_any_tm"] == "true"
    }.issubset(queue_ids)


def test_localization_manifest_hashes_bind_all_inputs_and_artifacts() -> None:
    manifest = json.loads(
        (ROOT / "reports/hx308-v02-localization/localization_manifest.json").read_text(
            encoding="utf-8"
        )
    )
    assert len(manifest["inputs"]) == 6
    assert len(manifest["artifacts"]) == 10
    assert len(manifest["executed_evidence"]) == 5
    for group in ("inputs", "artifacts", "executed_evidence"):
        for record in manifest[group].values():
            path = ROOT / record["path"]
            assert path.stat().st_size == record["bytes"]
            assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]
