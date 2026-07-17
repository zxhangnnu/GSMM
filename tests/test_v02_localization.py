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
        assert canonical["source_run_status"] == "completed"
        assert canonical["observation_status"] == "call"
        assert canonical["available_for_scoring"] == "true"
        assert policy[tool]["authorized_for_local_run"] == "true"
    for tool in ("wolfpsort", "tmbed"):
        canonical = crosswalk[policy[tool]["raw_status"]]
        assert canonical["source_run_status"] == "completed"
        assert canonical["observation_status"] == "call"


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
    counts = manifest["counts"]
    assert manifest["qa_status"] == "PASS_WITH_DECLARED_SIGNALP_SLOW_MODEL_GAP"
    assert counts["protein_count"] == PROTEIN_COUNT
    assert counts["modern_completed_baseline_rows"] == 3 * PROTEIN_COUNT
    assert counts["deeploc_fast_middle_truncation_required"] == 1023
    assert counts["deeploc_slow_middle_truncation_required"] == 33
    assert counts["deeploc_accurate_review_missing"] == 0
    assert counts["targetp_long_review_missing"] == 0
    assert counts["signalp_slow_review_rows"] == 0
    assert counts["signalp_slow_review_missing"] == counts["review_queue_proteins"]
    assert counts["review_queue_frozen_execution_rows"] == counts[
        "review_queue_proteins"
    ]
    assert counts["deeploc_accurate_review_rows"] == counts[
        "review_queue_proteins"
    ]
    assert counts["targetp_long_review_rows"] == counts["review_queue_proteins"]
    assert set(counts["conflicts_by_rule"]) == {
        f"LOC{number:03d}" for number in range(1, 12)
    }

    expected_ids: set[str] | None = None
    for tool in MODERN_TOOLS:
        rows = read_tsv(report / f"{tool}_raw.tsv")
        assert len(rows) == PROTEIN_COUNT
        ids = {row["gene_id"] for row in rows}
        assert len(ids) == PROTEIN_COUNT
        expected_ids = ids if expected_ids is None else expected_ids
        assert ids == expected_ids
        assert {row["source_run_status"] for row in rows} == {"completed"}
        assert {row["observation_status"] for row in rows} == {"call"}
        assert {row["available_for_scoring"] for row in rows} == {"true"}
        assert {row["executed"] for row in rows} == {"true"}
        assert all(row["prediction_label"] for row in rows)
        assert all(row["raw_output_sha256"] for row in rows)
        for row in rows:
            probabilities = json.loads(row["probabilities_json"])
            assert probabilities
            assert all(0.0 <= float(value) <= 1.0 for value in probabilities.values())
    deeploc = read_tsv(report / "deeploc_raw.tsv")
    assert sum(row["input_truncated"] == "true" for row in deeploc) == 1023
    for row in deeploc:
        if row["input_truncated"] == "true":
            assert row["input_segments"]
            assert not row["input_start_1based"]
            assert not row["input_end_1based"]

    consensus = read_tsv(report / "localization_consensus.tsv")
    assert len(consensus) == PROTEIN_COUNT
    assert {row["gene_id"] for row in consensus} == expected_ids
    assert {row["deeploc_source_run_status"] for row in consensus} == {"completed"}
    assert {row["targetp_source_run_status"] for row in consensus} == {"completed"}
    assert {row["signalp_source_run_status"] for row in consensus} == {"completed"}
    assert {row["wolf_source_run_status"] for row in consensus} == {"completed"}
    assert {row["tmbed_source_run_status"] for row in consensus} == {"completed"}
    assert {row["deeploc_selected_mode"] for row in consensus} == {
        "Fast;Short output", "Accurate;Short output"
    }
    assert sum(
        row["deeploc_selected_mode"] == "Accurate;Short output" for row in consensus
    ) == counts["deeploc_accurate_review_rows"]
    assert not any(row["authorization_gaps"] for row in consensus)

    conflicts = read_tsv(report / "localization_conflicts.tsv")
    assert len({row["conflict_id"] for row in conflicts}) == len(conflicts)
    assert len(conflicts) == counts["conflict_rows"]
    conflict_rules_by_gene: dict[str, set[str]] = {}
    for row in conflicts:
        conflict_rules_by_gene.setdefault(row["gene_id"], set()).add(row["rule_id"])
    assert all(
        "LOC010" in conflict_rules_by_gene.get(row["gene_id"], set())
        for row in consensus
        if row["topology_consensus_status"] == "modern_legacy_conflict"
    )
    queue = read_tsv(report / "localization_review_queue.tsv")
    queue_ids = {row["gene_id"] for row in queue}
    assert len(queue) == counts["review_queue_proteins"]
    assert {"A1117", "A1592", "A1593"}.issubset(queue_ids)
    assert {row["gene_id"] for row in conflicts}.issubset(queue_ids)
    assert {
        row["gene_id"] for row in consensus if row["tmbed_any_tm"] == "true"
    }.issubset(queue_ids)
    assert {row["deeploc_review_status"] for row in queue} == {
        "completed_accurate"
    }
    assert {row["targetp_review_status"] for row in queue} == {
        "completed_long_output"
    }
    assert {row["signalp_review_status"] for row in queue} == {
        "pending_slow_sequential_model_unavailable"
    }
    assert {row["review_status"] for row in queue} == {
        "pending_signalp_slow_sequential_model_unavailable"
    }


def test_localization_manifest_hashes_bind_all_inputs_and_artifacts() -> None:
    manifest = json.loads(
        (ROOT / "reports/hx308-v02-localization/localization_manifest.json").read_text(
            encoding="utf-8"
        )
    )
    assert len(manifest["inputs"]) >= 9
    assert len(manifest["artifacts"]) >= 10
    assert len(manifest["executed_evidence"]) == 5
    assert len(manifest["normalized_source_results"]) == 10
    for group in (
        "inputs", "artifacts", "executed_evidence", "normalized_source_results"
    ):
        for record in manifest[group].values():
            path = ROOT / record["path"]
            assert path.stat().st_size == record["bytes"]
            assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]
