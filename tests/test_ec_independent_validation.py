from gsmm.enzyme.validation import evaluate_independent_evidence, validation_summary


def _evidence(task_ids="T1;T2"):
    return [{"validation_id": "V1", "model_task_ids": task_ids}]


def test_independent_evidence_passes_only_when_all_mapped_tasks_pass():
    rows = evaluate_independent_evidence(
        _evidence(),
        [{"task_id": "T1", "status": "PASS"}, {"task_id": "T2", "status": "PASS"}],
    )
    assert rows[0]["validation_status"] == "PASS"
    assert validation_summary(rows)["verdict"] == "PASS_QUALITATIVE_WITH_QUANTITATIVE_GAPS"


def test_independent_evidence_reports_failed_and_missing_tasks():
    failed = evaluate_independent_evidence(
        _evidence(),
        [{"task_id": "T1", "status": "FAIL"}, {"task_id": "T2", "status": "PASS"}],
    )
    missing = evaluate_independent_evidence(
        _evidence("T3"), [{"task_id": "T1", "status": "PASS"}]
    )
    assert failed[0]["validation_status"] == "FAIL"
    assert missing[0]["validation_status"] == "ERROR"
