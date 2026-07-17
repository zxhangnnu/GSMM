"""Combine Stage 1 QA evidence without treating MEMOTE total score as a sole gate."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from gsmm.qa.sbml import sha256_file


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def evaluate_stage1_gate(
    model_path: Path,
    sbml_json_path: Path,
    memote_metadata_path: Path,
    memote_scorecard_path: Path,
    task_summary_path: Path,
    waiver_path: Path,
) -> dict[str, object]:
    model_hash = sha256_file(model_path)
    sbml = json.loads(sbml_json_path.read_text(encoding="utf-8"))
    memote = json.loads(memote_metadata_path.read_text(encoding="utf-8"))
    tasks = json.loads(task_summary_path.read_text(encoding="utf-8"))
    scorecard = _read_tsv(memote_scorecard_path)
    waivers = _read_tsv(waiver_path)
    valid_waivers = {
        (row["test_id"], row["parameter"])
        for row in waivers
        if row["model_sha256"] == model_hash
        and row["decision"] == "accepted"
        and row["rationale"].strip()
        and row["curator"].strip()
    }
    failed_memote = [
        row for row in scorecard
        if row["scope"] == "test" and row["result"] in {"failed", "error"}
    ]
    unresolved_memote = [
        row for row in failed_memote
        if (row["identifier"], row["parameter"]) not in valid_waivers
    ]
    artifact_hashes = memote.get("artifacts", {})
    artifact_hashes_valid = bool(artifact_hashes) and all(
        (memote_metadata_path.parent / filename).is_file()
        and sha256_file(memote_metadata_path.parent / filename) == expected_hash
        for filename, expected_hash in artifact_hashes.items()
    )
    checks = [
        {
            "gate_id": "model_hash_consistent",
            "status": "PASS" if sbml.get("model_sha256") == memote.get("model_sha256") == tasks.get("model_sha256") == model_hash else "FAIL",
            "details": model_hash,
        },
        {
            "gate_id": "sbml_l3_fbc_roundtrip",
            "status": "PASS" if sbml.get("status") == "PASS" else "FAIL",
            "details": f"structural_status={sbml.get('status')}",
        },
        {
            "gate_id": "memote_artifacts_and_provenance",
            "status": "PASS" if artifact_hashes_valid and memote.get("versions", {}).get("memote") == "0.17.0" else "FAIL",
            "details": f"exit_code={memote.get('exit_code')}; version={memote.get('versions', {}).get('memote')}",
        },
        {
            "gate_id": "memote_failed_tests_resolved",
            "status": "PASS" if not unresolved_memote else "INCOMPLETE",
            "details": f"failed_or_error={len(failed_memote)}; unresolved={len(unresolved_memote)}; accepted_waivers={len(valid_waivers)}",
        },
        {
            "gate_id": "required_custom_tasks",
            "status": tasks.get("required_task_gate", "INCOMPLETE"),
            "details": json.dumps(tasks.get("status_counts", {}), sort_keys=True),
        },
        {
            "gate_id": "memote_total_score",
            "status": "INFORMATIONAL",
            "details": str(memote.get("memote_total_score", "")),
        },
    ]
    if any(row["status"] == "FAIL" for row in checks):
        overall = "FAIL"
    elif any(row["status"] == "INCOMPLETE" for row in checks):
        overall = "INCOMPLETE"
    else:
        overall = "PASS"
    return {
        "model_path": model_path.as_posix(),
        "model_sha256": model_hash,
        "overall_gate": overall,
        "checks": checks,
        "unresolved_memote_failures": [
            {"test_id": row["identifier"], "parameter": row["parameter"], "result": row["result"]}
            for row in unresolved_memote
        ],
        "interpretation": "MEMOTE total score is informational; release PASS additionally requires structural integrity, resolved individual MEMOTE failures, and every required custom task to pass.",
    }
