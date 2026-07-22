"""Translate reviewed base-model metabolic-task bindings onto an ecModel."""

from __future__ import annotations

from typing import Mapping, Sequence


def _ids(value: str) -> list[str]:
    return [part for part in value.split(";") if part]


def _join(values: Sequence[str]) -> str:
    return ";".join(dict.fromkeys(values))


def translate_task_bindings(
    binding_rows: Sequence[Mapping[str, str]],
    crosswalk_rows: Sequence[Mapping[str, str]],
    *,
    source_scope: str,
    target_scope: str,
    fixed_exchange_uptake_rate: float | None = None,
) -> list[dict[str, str]]:
    """Map base reaction directions to the ecModel's aggregate capacity arms."""

    if fixed_exchange_uptake_rate is not None and fixed_exchange_uptake_rate <= 0:
        raise ValueError("fixed_exchange_uptake_rate must be positive")

    arms: dict[str, dict[str, str]] = {}
    for row in crosswalk_rows:
        arms.setdefault(row["base_reaction_id"], {})[row["direction"]] = row[
            "capacity_reaction_id"
        ]

    def positive(reaction_id: str) -> str:
        return arms.get(reaction_id, {}).get("forward", reaction_id)

    def reverse_positive(reaction_id: str) -> str:
        return arms.get(reaction_id, {}).get("reverse", reaction_id)

    def all_directions(reaction_id: str) -> list[str]:
        mapped = arms.get(reaction_id, {})
        return [mapped[key] for key in ("forward", "reverse") if key in mapped] or [
            reaction_id
        ]

    def condition_bounds(value: str) -> str:
        translated: list[str] = []
        for assignment in _ids(value):
            reaction_id, raw_bounds = assignment.split("=", 1)
            lower_text, upper_text = raw_bounds.split(",", 1)
            lower, upper = float(lower_text), float(upper_text)
            if (
                fixed_exchange_uptake_rate is not None
                and reaction_id.startswith("EX_")
                and lower == upper
                and lower < 0
            ):
                lower = upper = -fixed_exchange_uptake_rate
            mapped = arms.get(reaction_id)
            if not mapped:
                translated.append(f"{reaction_id}={lower:g},{upper:g}")
                continue
            if "forward" in mapped:
                translated.append(
                    f"{mapped['forward']}={max(0.0, lower):g},{max(0.0, upper):g}"
                )
            if "reverse" in mapped:
                translated.append(
                    f"{mapped['reverse']}={max(0.0, -upper):g},{max(0.0, -lower):g}"
                )
        return _join(translated)

    output = []
    for source in binding_rows:
        if source["model_scope"] != source_scope:
            continue
        row = dict(source)
        row["model_scope"] = target_scope
        if row["target_type"] == "reaction":
            row["target_ids"] = _join([positive(item) for item in _ids(row["target_ids"])])
        row["condition_bounds"] = condition_bounds(row["condition_bounds"])
        required = [positive(item) for item in _ids(row["required_reaction_ids"])]
        required.extend(
            reverse_positive(item) for item in _ids(row["required_reverse_reaction_ids"])
        )
        row["required_reaction_ids"] = _join(required)
        row["required_reverse_reaction_ids"] = ""
        row["forbidden_reaction_ids"] = _join(
            [
                mapped
                for item in _ids(row["forbidden_reaction_ids"])
                for mapped in all_directions(item)
            ]
        )
        row["notes"] = (
            f"{row['notes']} ecModel translation: each split base reaction was mapped "
            "to its aggregate direction-capacity arm; reverse requirements become "
            "positive reverse-arm requirements."
            + (
                f" Fixed negative exchange inputs were normalized to "
                f"{fixed_exchange_uptake_rate:g} for topology-only ecModel tasks."
                if fixed_exchange_uptake_rate is not None
                else ""
            )
        )
        output.append(row)
    return output
