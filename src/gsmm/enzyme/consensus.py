"""Conservative consensus rules for reaction-specific ML kcat candidates."""

from __future__ import annotations

from math import isfinite, log10
from statistics import median
from typing import Mapping, Sequence


def _number(row: Mapping[str, object], column: str) -> float | None:
    try:
        value = float(row[column])
    except (KeyError, TypeError, ValueError):
        return None
    return value if isfinite(value) else None


def _truthy(value: object) -> bool:
    return str(value).strip().casefold() in {"1", "true", "yes"}


def build_ml_consensus(
    applicability_rows: Sequence[Mapping[str, object]],
    catpred_rows: Sequence[Mapping[str, object]],
    turnup_rows: Sequence[Mapping[str, object]],
    policy: Mapping[str, object],
) -> list[dict[str, object]]:
    """Combine available predictions without pretending correlated models are replicates."""

    catpred = {str(row["prediction_id"]): row for row in catpred_rows}
    turnup = {str(row["prediction_id"]): row for row in turnup_rows}
    consensus_policy = policy["consensus"]
    review_policy = policy["review"]
    minimum = float(consensus_policy["minimum_kcat_s"])
    maximum = float(consensus_policy["maximum_kcat_s"])
    disagreement_threshold = float(
        review_policy["flag_absolute_log10_disagreement_at_or_above"]
    )
    width_threshold = float(
        review_policy["flag_interval_width_log10_at_or_above"]
    )
    output: list[dict[str, object]] = []

    for applicability in applicability_rows:
        prediction_id = str(applicability["prediction_id"])
        candidates: list[tuple[str, float, float, float]] = []
        cat_point = cat_lower = cat_upper = None
        cat = catpred.get(prediction_id)
        if str(applicability["catpred_status"]) == "ready" and cat is not None:
            point = _number(cat, "Prediction_log10")
            sd = _number(cat, "SD_total")
            if point is not None and sd is not None and sd >= 0:
                candidate_value = 10**point
                if minimum <= candidate_value <= maximum:
                    cat_point = point
                    cat_lower = point - 1.96 * sd
                    cat_upper = point + 1.96 * sd
                    candidates.append(("CatPred", cat_point, cat_lower, cat_upper))

        turn_point = turn_lower = turn_upper = None
        turn = turnup.get(prediction_id)
        if str(applicability["turnup_status"]) == "ready" and turn is not None:
            value = _number(turn, "kcat [s^(-1)]")
            if (
                value is not None
                and minimum <= value <= maximum
                and _truthy(turn.get("complete"))
            ):
                turn_point = log10(value)
                turn_lower = turn_point - 0.69
                turn_upper = turn_point + 0.69
                candidates.append(("TurNuP", turn_point, turn_lower, turn_upper))

        if candidates:
            selected_point = median(candidate[1] for candidate in candidates)
            selected_lower = min(candidate[2] for candidate in candidates)
            selected_upper = max(candidate[3] for candidate in candidates)
            model_names = "+".join(candidate[0] for candidate in candidates)
            status = "selected_two_model_consensus" if len(candidates) == 2 else "selected_single_model"
            confidence = "correlated_two_model" if len(candidates) == 2 else "low_single_model"
        else:
            selected_point = selected_lower = selected_upper = None
            model_names = ""
            status = "retain_declared_default"
            confidence = "no_applicable_valid_prediction"

        disagreement = (
            abs(cat_point - turn_point)
            if cat_point is not None and turn_point is not None
            else None
        )
        interval_width = (
            selected_upper - selected_lower
            if selected_upper is not None and selected_lower is not None
            else None
        )
        output.append(
            {
                "prediction_id": prediction_id,
                "base_reaction_id": applicability["base_reaction_id"],
                "direction": applicability["direction"],
                "enzyme_index": applicability["enzyme_index"],
                "genes": applicability["genes"],
                "sequence_sha256": applicability.get("sequence_sha256", ""),
                "catpred_chemical_input_sha256": applicability.get(
                    "catpred_chemical_input_sha256", ""
                ),
                "turnup_chemical_input_sha256": applicability.get(
                    "turnup_chemical_input_sha256", ""
                ),
                "selection_status": status,
                "confidence_class": confidence,
                "models": model_names,
                "catpred_log10": cat_point if cat_point is not None else "",
                "catpred_lower_log10": cat_lower if cat_lower is not None else "",
                "catpred_upper_log10": cat_upper if cat_upper is not None else "",
                "turnup_log10": turn_point if turn_point is not None else "",
                "turnup_lower_log10": turn_lower if turn_lower is not None else "",
                "turnup_upper_log10": turn_upper if turn_upper is not None else "",
                "absolute_log10_disagreement": disagreement if disagreement is not None else "",
                "kcat_consensus_s": 10**selected_point if selected_point is not None else "",
                "kcat_lower_s": 10**selected_lower if selected_lower is not None else "",
                "kcat_upper_s": 10**selected_upper if selected_upper is not None else "",
                "interval_width_log10": interval_width if interval_width is not None else "",
                "review_flag_disagreement": (
                    disagreement is not None and disagreement >= disagreement_threshold
                ),
                "review_flag_wide_interval": (
                    interval_width is not None and interval_width >= width_threshold
                ),
                "evidence_independence": "correlated_machine_learning_evidence",
            }
        )
    return output
