from gsmm.enzyme.consensus import build_ml_consensus


POLICY = {
    "consensus": {"minimum_kcat_s": 1e-6, "maximum_kcat_s": 1e7},
    "review": {
        "flag_absolute_log10_disagreement_at_or_above": 1.0,
        "flag_interval_width_log10_at_or_above": 2.0,
    },
}


def _applicability():
    return [
        {
            "prediction_id": "R1:forward:E001",
            "base_reaction_id": "R1",
            "direction": "forward",
            "enzyme_index": "1",
            "genes": "g1",
            "sequence_sha256": "a" * 64,
            "catpred_chemical_input_sha256": "b" * 64,
            "turnup_chemical_input_sha256": "c" * 64,
            "catpred_status": "ready",
            "turnup_status": "ready",
        }
    ]


def test_two_model_consensus_uses_log_median_and_envelope():
    rows = build_ml_consensus(
        _applicability(),
        [{"prediction_id": "R1:forward:E001", "Prediction_log10": 1, "SD_total": 0.5}],
        [{"prediction_id": "R1:forward:E001", "kcat [s^(-1)]": 1000, "complete": True}],
        POLICY,
    )
    row = rows[0]
    assert row["selection_status"] == "selected_two_model_consensus"
    assert row["kcat_consensus_s"] == 100
    assert row["review_flag_disagreement"] is True
    assert row["kcat_lower_s"] == 10 ** (1 - 1.96 * 0.5)
    assert row["kcat_upper_s"] == 10 ** (3 + 0.69)
    assert row["sequence_sha256"] == "a" * 64
    assert row["catpred_chemical_input_sha256"] == "b" * 64
    assert row["turnup_chemical_input_sha256"] == "c" * 64


def test_invalid_or_incomplete_predictions_retain_default():
    rows = build_ml_consensus(
        _applicability(),
        [{"prediction_id": "R1:forward:E001", "Prediction_log10": "nan", "SD_total": 1}],
        [{"prediction_id": "R1:forward:E001", "kcat [s^(-1)]": 5, "complete": False}],
        POLICY,
    )
    assert rows[0]["selection_status"] == "retain_declared_default"
    assert rows[0]["kcat_consensus_s"] == ""
