"""Build the iHX308 v0.2 localization run ledger and conservative consensus."""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import platform
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from cobra.io import load_json_model


FREEZE_DATE = "2026-07-17"
PROTEIN_COUNT = 9326
MODERN_TOOLS = ("deeploc", "targetp", "signalp")
EXECUTED_TOOLS = ("wolfpsort", "tmbed")

RAW_FIELDS = (
    "gene_id", "protein_length", "sequence_sha256", "tool_id",
    "selected_version", "source_family", "baseline_mode", "forced_review_mode",
    "organism_mode", "raw_status", "source_run_status", "observation_status",
    "available_for_scoring", "authorized_for_local_run", "executed",
    "run_scope", "run_mode", "prediction_label", "probabilities_json",
    "sorting_signal", "membrane_type", "cleavage_site", "input_truncated",
    "input_length", "input_segments", "input_start_1based", "input_end_1based",
    "would_truncate_fast", "would_truncate_slow", "raw_output_path",
    "raw_output_sha256", "notes",
)

CONSENSUS_FIELDS = (
    "gene_id", "protein_length", "sequence_sha256", "contains_unknown_residue",
    "deeploc_source_run_status", "deeploc_observation_status",
    "targetp_source_run_status", "targetp_observation_status",
    "signalp_source_run_status", "signalp_observation_status",
    "deeploc_selected_mode", "deeploc_prediction_label",
    "deeploc_probabilities_json", "deeploc_sorting_signal",
    "deeploc_membrane_type", "deeploc_input_truncated", "deeploc_input_segments",
    "targetp_prediction_label", "targetp_probabilities_json",
    "targetp_sorting_signal", "targetp_cleavage_site",
    "signalp_prediction_label", "signalp_probabilities_json",
    "signalp_sorting_signal", "signalp_cleavage_site",
    "wolf_source_run_status", "wolf_observation_status", "wolf_primary_raw",
    "wolf_primary_compartment", "wolf_primary_score", "wolf_all_scores",
    "wolf_fallback_chunked", "wolf_fallback_chunk_count",
    "tmbed_source_run_status", "tmbed_observation_status",
    "tmbed_signal_peptide", "tmbed_signal_segment", "tmbed_alpha_tm_count",
    "tmbed_alpha_tm_segments", "tmbed_beta_tm_count", "tmbed_beta_tm_segments",
    "tmbed_any_tm", "tmbed_multipass", "tmbed_chunked",
    "tmbed_orientation_reliable", "provisional_compartment",
    "compartment_evidence_basis", "compartment_consensus_status",
    "topology_evidence_basis", "topology_consensus_status",
    "authorization_gaps", "forced_review_gaps", "conflict_count", "conflict_rule_ids",
    "localization_evidence_status",
)

CONFLICT_FIELDS = (
    "conflict_id", "gene_id", "rule_id", "severity", "conflict_status",
    "wolf_primary_compartment", "wolf_primary_score", "tmbed_condition",
    "tmbed_signal_peptide", "tmbed_any_tm", "tmbed_multipass",
    "wolf_evidence_id", "tmbed_evidence_id", "modern_tool_confirmation_status",
    "deeploc_prediction_label", "targetp_prediction_label",
    "signalp_prediction_label", "modern_evidence_ids", "reason",
)

REVIEW_FIELDS = (
    "gene_id", "review_reasons", "highest_priority", "modern_tool_requirement",
    "deeploc_required_mode", "targetp_required_output", "signalp_required_mode",
    "current_compartment", "current_tmbed_any_tm", "current_tmbed_signal_peptide",
    "deeploc_review_status", "targetp_review_status", "signalp_review_status",
    "review_status",
)

RUN_LEDGER_FIELDS = (
    "tool_id", "selected_version", "source_family", "raw_status",
    "source_run_status", "observation_status", "available_for_scoring",
    "authorized_for_local_run", "executed", "protein_rows", "baseline_mode",
    "forced_review_mode", "organism_mode", "source_url",
    "license_or_access_boundary", "evidence_role",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(
    path: Path,
    fields: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def as_bool(value: str) -> bool:
    normalized = value.strip().lower()
    if normalized not in {"true", "false"}:
        raise ValueError(f"Expected true/false, observed {value!r}")
    return normalized == "true"


def load_status_crosswalk(path: Path) -> dict[str, dict[str, str]]:
    crosswalk: dict[str, dict[str, str]] = {}
    for row in read_tsv(path):
        raw = row["raw_status"]
        if row["domain"] != "general":
            continue
        if raw in crosswalk:
            raise ValueError(f"Duplicate general raw status: {raw}")
        if row["source_run_status"] not in {
            "completed", "not_run_unlicensed", "not_run_invalid_input",
            "not_run_out_of_scope", "failed_runtime",
        }:
            raise ValueError(f"Unsupported source_run_status: {row}")
        if row["observation_status"] not in {
            "call", "support", "no_support", "hit", "no_hit", "no_call",
            "not_applicable",
        }:
            raise ValueError(f"Unsupported observation_status: {row}")
        crosswalk[raw] = row
    return crosswalk


def load_run_policy(
    path: Path,
    status_crosswalk: Mapping[str, Mapping[str, str]],
) -> dict[str, dict[str, str]]:
    rows = read_tsv(path)
    policy: dict[str, dict[str, str]] = {}
    for row in rows:
        tool = row["tool_id"]
        if tool in policy:
            raise ValueError(f"Duplicate localization tool policy: {tool}")
        if row["raw_status"] not in status_crosswalk:
            raise ValueError(f"{tool}: raw status lacks canonical crosswalk")
        canonical = status_crosswalk[row["raw_status"]]
        if (
            row["expected_source_run_status"] != canonical["source_run_status"]
            or row["expected_observation_status"] != canonical["observation_status"]
        ):
            raise ValueError(f"{tool}: declared and canonical statuses disagree")
        authorized = as_bool(row["authorized_for_local_run"])
        completed = canonical["source_run_status"] == "completed"
        if completed != authorized:
            raise ValueError(
                f"{tool}: completed execution and authorization must agree"
            )
        policy[tool] = row
    expected = set(MODERN_TOOLS + EXECUTED_TOOLS)
    if set(policy) != expected:
        raise ValueError(
            f"Localization tool set mismatch: missing={sorted(expected - set(policy))}, "
            f"extra={sorted(set(policy) - expected)}"
        )
    return policy


def validate_topology(rows: Sequence[Mapping[str, str]]) -> None:
    if len(rows) != PROTEIN_COUNT:
        raise ValueError(f"Expected {PROTEIN_COUNT} topology rows, observed {len(rows)}")
    ids = [row["gene_id"] for row in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("Localization topology contains duplicate gene IDs")
    for row in rows:
        if not re.fullmatch(r"[0-9a-f]{64}", row["sequence_sha256"]):
            raise ValueError(f"Invalid sequence SHA-256 for {row['gene_id']}")
        if int(row["protein_length"]) <= 0:
            raise ValueError(f"Non-positive protein length for {row['gene_id']}")
        for field in (
            "tmbed_signal_peptide", "tmbed_any_tm", "tmbed_multipass",
            "tmbed_chunked", "tmbed_orientation_reliable",
        ):
            as_bool(row[field])


def verify_legacy_evidence_manifest(
    root: Path,
    manifest_path: Path,
) -> dict[str, dict[str, Any]]:
    rows = {row["artifact"]: row for row in read_tsv(manifest_path)}
    required = {
        "raw_protein_input", "wolfpsort_primary", "wolfpsort_fallback",
        "tmbed_merged_predictions", "full_localization_topology",
    }
    missing = required - set(rows)
    if missing:
        raise ValueError(f"Legacy localization manifest lacks {sorted(missing)}")
    records: dict[str, dict[str, Any]] = {}
    for artifact in sorted(required):
        row = rows[artifact]
        path = root / row["path"]
        if not path.is_file():
            raise FileNotFoundError(path)
        observed = sha256(path)
        if observed != row["sha256"]:
            raise ValueError(
                f"{artifact}: expected {row['sha256']}, observed {observed}"
            )
        records[artifact] = {
            "path": row["path"],
            "sha256": observed,
            "bytes": path.stat().st_size,
            "record_count": int(row["record_count"]),
            "tracking_policy": row["tracking_policy"],
        }
    return records


def map_source_inventory(
    rows: Sequence[Mapping[str, str]],
) -> dict[str, Mapping[str, str]]:
    names = {
        "DeepLoc": "deeploc",
        "TargetP": "targetp",
        "SignalP": "signalp",
        "WoLF PSORT standalone": "wolfpsort",
        "TMbed": "tmbed",
    }
    mapped: dict[str, Mapping[str, str]] = {}
    for row in rows:
        if row["resource"] in names:
            mapped[names[row["resource"]]] = row
    expected = set(MODERN_TOOLS + EXECUTED_TOOLS)
    if set(mapped) != expected:
        raise ValueError(
            f"Localization source inventory mismatch: missing={sorted(expected - set(mapped))}"
        )
    return mapped


def load_completed_rows(
    topology: Sequence[Mapping[str, str]],
    policy: Mapping[str, str],
    canonical: Mapping[str, str],
    normalized_path: Path,
) -> list[dict[str, str]]:
    """Import a complete, normalized local-tool baseline without touching licensed assets."""
    if canonical["source_run_status"] != "completed":
        raise ValueError(f"{policy['tool_id']}: completed source requires completed policy")
    manifest_path = normalized_path.with_suffix(".manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest["normalized_sha256"] != sha256(normalized_path):
        raise ValueError(f"Normalized source hash mismatch: {normalized_path}")
    source_rows = read_tsv(normalized_path)
    if int(manifest["protein_rows"]) != len(source_rows):
        raise ValueError(f"Normalized source row count mismatch: {normalized_path}")
    by_id = {row["gene_id"]: row for row in source_rows}
    if len(by_id) != len(source_rows):
        raise ValueError(f"Duplicate normalized predictions in {normalized_path}")
    expected = {row["gene_id"] for row in topology}
    if set(by_id) != expected:
        missing = sorted(expected - set(by_id))
        extra = sorted(set(by_id) - expected)
        raise ValueError(
            f"{policy['tool_id']}: normalized coverage mismatch; "
            f"missing={missing[:10]}, extra={extra[:10]}"
        )
    output: list[dict[str, str]] = []
    tool = policy["tool_id"]
    for protein in topology:
        source = by_id[protein["gene_id"]]
        if source["tool_id"] != tool:
            raise ValueError(f"{protein['gene_id']}: normalized tool mismatch")
        if source["selected_version"] != policy["selected_version"]:
            raise ValueError(f"{protein['gene_id']}: normalized version mismatch")
        if source["run_scope"] != "full_baseline":
            raise ValueError(f"{protein['gene_id']}: baseline run scope mismatch")
        try:
            probabilities = json.loads(source["probabilities_json"])
        except json.JSONDecodeError as error:
            raise ValueError(
                f"{protein['gene_id']}: invalid normalized probability JSON"
            ) from error
        if not probabilities or any(
            not 0.0 <= float(value) <= 1.0 for value in probabilities.values()
        ):
            raise ValueError(f"{protein['gene_id']}: invalid normalized probabilities")
        length = int(protein["protein_length"])
        truncated = as_bool(source["input_truncated"])
        output.append({
            "gene_id": protein["gene_id"],
            "protein_length": str(length),
            "sequence_sha256": protein["sequence_sha256"],
            "tool_id": tool,
            "selected_version": policy["selected_version"],
            "source_family": policy["source_family"],
            "baseline_mode": policy["full_baseline_mode"],
            "forced_review_mode": policy["forced_review_mode"],
            "organism_mode": policy["organism_mode"],
            "raw_status": policy["raw_status"],
            "source_run_status": canonical["source_run_status"],
            "observation_status": canonical["observation_status"],
            "available_for_scoring": canonical["available_for_scoring"],
            "authorized_for_local_run": policy["authorized_for_local_run"],
            "executed": "true",
            "run_scope": source["run_scope"],
            "run_mode": source["run_mode"],
            "prediction_label": source["prediction_label"],
            "probabilities_json": source["probabilities_json"],
            "sorting_signal": source["sorting_signal"],
            "membrane_type": source.get("membrane_type", ""),
            "cleavage_site": source["cleavage_site"],
            "input_truncated": source["input_truncated"],
            "input_length": source["input_length"] or str(length),
            "input_segments": source["input_segments"],
            "input_start_1based": "" if truncated else "1",
            "input_end_1based": "" if truncated else str(length),
            "would_truncate_fast": (
                str(length > 1022).lower() if tool == "deeploc" else ""
            ),
            "would_truncate_slow": (
                str(length > 4000).lower() if tool == "deeploc" else ""
            ),
            "raw_output_path": source["raw_output_id"],
            "raw_output_sha256": source["raw_output_sha256"],
            "notes": (
                "Authorized local baseline completed; normalized result preserves the "
                "raw external output identifier and SHA-256 without tracking licensed assets."
            ),
        })
    return output


def load_review_results(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    manifest = json.loads(path.with_suffix(".manifest.json").read_text(encoding="utf-8"))
    if manifest["normalized_sha256"] != sha256(path):
        raise ValueError(f"Forced-review source hash mismatch: {path}")
    rows = read_tsv(path)
    if int(manifest["protein_rows"]) != len(rows):
        raise ValueError(f"Forced-review row count mismatch: {path}")
    if any(row["run_scope"] != "forced_review" for row in rows):
        raise ValueError(f"Non-review row found in forced-review source: {path}")
    result = {row["gene_id"]: row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate forced-review results in {path}")
    return result


def load_conflict_rules(path: Path) -> list[dict[str, Any]]:
    rules: list[dict[str, Any]] = []
    seen: set[str] = set()
    allowed_conditions = {"multipass", "no_tm", "signal_peptide"}
    for row in read_tsv(path):
        if row["rule_id"] in seen:
            raise ValueError(f"Duplicate localization conflict rule: {row['rule_id']}")
        seen.add(row["rule_id"])
        if row["tmbed_condition"] not in allowed_conditions:
            raise ValueError(f"Unsupported TMbed conflict condition: {row}")
        rules.append({
            **row,
            "compartments": set(row["wolf_primary_compartments"].split(";")),
        })
    return rules


def _condition_matches(row: Mapping[str, str], condition: str) -> bool:
    if condition == "multipass":
        return as_bool(row["tmbed_multipass"])
    if condition == "no_tm":
        return not as_bool(row["tmbed_any_tm"])
    if condition == "signal_peptide":
        return as_bool(row["tmbed_signal_peptide"])
    raise ValueError(condition)


def build_conflicts(
    topology: Sequence[Mapping[str, str]],
    rules: Sequence[Mapping[str, Any]],
    modern_rows: Mapping[str, Mapping[str, Mapping[str, str]]] | None = None,
    deeploc_review_rows: Mapping[str, Mapping[str, str]] | None = None,
) -> list[dict[str, str]]:
    deeploc_review_rows = deeploc_review_rows or {}
    conflicts: list[dict[str, str]] = []
    for protein in topology:
        compartment = protein["wolf_primary_compartment"]
        for rule in rules:
            if compartment not in rule["compartments"]:
                continue
            if not _condition_matches(protein, rule["tmbed_condition"]):
                continue
            gene_id = protein["gene_id"]
            modern = {
                tool: modern_rows.get(tool, {}).get(gene_id, {})
                for tool in MODERN_TOOLS
            } if modern_rows else {tool: {} for tool in MODERN_TOOLS}
            deep_is_review = gene_id in deeploc_review_rows
            if deep_is_review:
                modern["deeploc"] = deeploc_review_rows[gene_id]
            conflicts.append({
                "conflict_id": f"{rule['rule_id']}:{protein['gene_id']}",
                "gene_id": gene_id,
                "rule_id": rule["rule_id"],
                "severity": rule["severity"],
                "conflict_status": rule["conflict_status"],
                "wolf_primary_compartment": compartment,
                "wolf_primary_score": protein["wolf_primary_score"],
                "tmbed_condition": rule["tmbed_condition"],
                "tmbed_signal_peptide": protein["tmbed_signal_peptide"],
                "tmbed_any_tm": protein["tmbed_any_tm"],
                "tmbed_multipass": protein["tmbed_multipass"],
                "wolf_evidence_id": f"wolfpsort:{protein['gene_id']}",
                "tmbed_evidence_id": f"tmbed:{protein['gene_id']}",
                "modern_tool_confirmation_status": (
                    "accurate_review_completed" if deep_is_review
                    else "baseline_completed" if modern_rows
                    else "not_run_unlicensed"
                ),
                "deeploc_prediction_label": modern["deeploc"].get("prediction_label", ""),
                "targetp_prediction_label": modern["targetp"].get("prediction_label", ""),
                "signalp_prediction_label": modern["signalp"].get("prediction_label", ""),
                "modern_evidence_ids": (
                    ";".join([
                        f"deeploc:{gene_id}:{'accurate' if deep_is_review else 'fast'}",
                        f"targetp:{gene_id}:baseline",
                        f"signalp:{gene_id}:fast",
                    ])
                    if modern_rows else ""
                ),
                "reason": rule["reason"],
            })
    return sorted(conflicts, key=lambda row: (row["gene_id"], row["rule_id"]))


DEEPLOC_COMPARTMENT_MAP = {
    "Cytoplasm": "cytosol",
    "Nucleus": "nucleus",
    "Extracellular": "extracellular",
    "Cell membrane": "plasma_membrane",
    "Mitochondrion": "mitochondrion",
    "Plastid": "plastid",
    "Endoplasmic reticulum": "endoplasmic_reticulum",
    "Lysosome/Vacuole": "lysosome_vacuole",
    "Golgi apparatus": "golgi",
    "Peroxisome": "peroxisome",
}


def deeploc_compartments(label: str) -> set[str]:
    compartments = {
        DEEPLOC_COMPARTMENT_MAP[item]
        for item in label.split("|")
        if item in DEEPLOC_COMPARTMENT_MAP
    }
    if "lysosome_vacuole" in compartments:
        compartments.remove("lysosome_vacuole")
        compartments.update({"lysosome", "vacuole"})
    return compartments


def load_modern_conflict_rules(path: Path) -> list[dict[str, str]]:
    rows = read_tsv(path)
    allowed = {
        "deeploc_wolf_disjoint",
        "targetp_mtp_deeploc_not_mitochondrial",
        "signalp_sp_deeploc_not_secretory",
        "signalp_tmbed_signal_disagreement",
        "deeploc_tmbed_tm_disagreement",
        "deeploc_plastid_call",
    }
    if len({row["rule_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate modern localization conflict rule")
    for row in rows:
        if row["condition"] not in allowed:
            raise ValueError(f"Unsupported modern conflict condition: {row}")
    return rows


def _modern_condition_matches(
    condition: str,
    protein: Mapping[str, str],
    deeploc: Mapping[str, str],
    targetp: Mapping[str, str],
    signalp: Mapping[str, str],
) -> bool:
    deep = deeploc_compartments(deeploc["prediction_label"])
    wolf = set(protein["wolf_primary_compartment"].split("|"))
    if condition == "deeploc_wolf_disjoint":
        return bool(deep) and deep.isdisjoint(wolf)
    if condition == "targetp_mtp_deeploc_not_mitochondrial":
        return targetp["prediction_label"] == "mTP" and "mitochondrion" not in deep
    if condition == "signalp_sp_deeploc_not_secretory":
        secretory = {
            "extracellular", "endoplasmic_reticulum", "golgi", "lysosome",
            "vacuole", "plasma_membrane",
        }
        return signalp["prediction_label"] == "SP" and deep.isdisjoint(secretory)
    if condition == "signalp_tmbed_signal_disagreement":
        return (signalp["prediction_label"] == "SP") != as_bool(
            protein["tmbed_signal_peptide"]
        )
    if condition == "deeploc_tmbed_tm_disagreement":
        deep_transmembrane = (
            "Transmembrane" in deeploc.get("membrane_type", "").split("|")
        )
        return deep_transmembrane != as_bool(protein["tmbed_any_tm"])
    if condition == "deeploc_plastid_call":
        return "plastid" in deep
    raise ValueError(condition)


def build_modern_conflicts(
    topology: Sequence[Mapping[str, str]],
    modern_rows: Mapping[str, Mapping[str, Mapping[str, str]]],
    review_rows: Mapping[str, Mapping[str, str]],
    rules: Sequence[Mapping[str, str]],
) -> list[dict[str, str]]:
    conflicts: list[dict[str, str]] = []
    for protein in topology:
        gene_id = protein["gene_id"]
        baseline_deep = modern_rows["deeploc"][gene_id]
        deeploc = review_rows.get(gene_id, baseline_deep)
        targetp = modern_rows["targetp"][gene_id]
        signalp = modern_rows["signalp"][gene_id]
        for rule in rules:
            if not _modern_condition_matches(
                rule["condition"], protein, deeploc, targetp, signalp
            ):
                continue
            evidence_ids = [
                f"deeploc:{gene_id}:{'accurate' if gene_id in review_rows else 'fast'}",
                f"targetp:{gene_id}:baseline",
                f"signalp:{gene_id}:fast",
            ]
            conflicts.append({
                "conflict_id": f"{rule['rule_id']}:{gene_id}",
                "gene_id": gene_id,
                "rule_id": rule["rule_id"],
                "severity": rule["severity"],
                "conflict_status": rule["conflict_status"],
                "wolf_primary_compartment": protein["wolf_primary_compartment"],
                "wolf_primary_score": protein["wolf_primary_score"],
                "tmbed_condition": rule["condition"],
                "tmbed_signal_peptide": protein["tmbed_signal_peptide"],
                "tmbed_any_tm": protein["tmbed_any_tm"],
                "tmbed_multipass": protein["tmbed_multipass"],
                "wolf_evidence_id": f"wolfpsort:{gene_id}",
                "tmbed_evidence_id": f"tmbed:{gene_id}",
                "modern_tool_confirmation_status": (
                    "accurate_review_completed" if gene_id in review_rows
                    else "baseline_completed_review_required"
                ),
                "deeploc_prediction_label": deeploc["prediction_label"],
                "targetp_prediction_label": targetp["prediction_label"],
                "signalp_prediction_label": signalp["prediction_label"],
                "modern_evidence_ids": ";".join(evidence_ids),
                "reason": rule["reason"],
            })
    return sorted(conflicts, key=lambda row: (row["gene_id"], row["rule_id"]))


def build_consensus(
    topology: Sequence[Mapping[str, str]],
    policy: Mapping[str, Mapping[str, str]],
    status_crosswalk: Mapping[str, Mapping[str, str]],
    conflicts: Sequence[Mapping[str, str]],
    modern_rows: Mapping[str, Mapping[str, Mapping[str, str]]],
    deeploc_review_rows: Mapping[str, Mapping[str, str]],
    targetp_review_rows: Mapping[str, Mapping[str, str]],
    review_ids: set[str],
) -> list[dict[str, str]]:
    conflict_ids: dict[str, list[str]] = defaultdict(list)
    for row in conflicts:
        conflict_ids[row["gene_id"]].append(row["rule_id"])
    statuses = {
        tool: status_crosswalk[policy[tool]["raw_status"]]
        for tool in policy
    }
    rows: list[dict[str, str]] = []
    for protein in topology:
        gene_id = protein["gene_id"]
        rules = sorted(conflict_ids.get(gene_id, []))
        deep_baseline = modern_rows["deeploc"][gene_id]
        deep = deeploc_review_rows.get(gene_id, deep_baseline)
        targetp = modern_rows["targetp"][gene_id]
        signalp = modern_rows["signalp"][gene_id]
        deep_compartments = deeploc_compartments(deep["prediction_label"])
        wolf_compartments = set(protein["wolf_primary_compartment"].split("|"))
        compartment_agreement = bool(deep_compartments & wolf_compartments)
        if compartment_agreement:
            compartment_status = "supported_modern_legacy"
            compartment_basis = "deeploc+wolfpsort_agreement"
        else:
            compartment_status = "modern_legacy_conflict"
            compartment_basis = "deeploc+wolfpsort_disjoint"
        deep_transmembrane = "Transmembrane" in deep.get("membrane_type", "").split("|")
        tmbed_tm = as_bool(protein["tmbed_any_tm"])
        if deep_transmembrane == tmbed_tm:
            topology_status = "supported_modern_legacy"
        else:
            topology_status = "modern_legacy_conflict"
        review_gaps: list[str] = []
        if gene_id in review_ids:
            if gene_id not in deeploc_review_rows:
                review_gaps.append("deeploc_accurate")
            if gene_id not in targetp_review_rows:
                review_gaps.append("targetp_long_output")
            review_gaps.append("signalp_slow_sequential_model_unavailable")
        rows.append({
            "gene_id": gene_id,
            "protein_length": protein["protein_length"],
            "sequence_sha256": protein["sequence_sha256"],
            "contains_unknown_residue": protein["contains_unknown_residue"],
            "deeploc_source_run_status": statuses["deeploc"]["source_run_status"],
            "deeploc_observation_status": statuses["deeploc"]["observation_status"],
            "targetp_source_run_status": statuses["targetp"]["source_run_status"],
            "targetp_observation_status": statuses["targetp"]["observation_status"],
            "signalp_source_run_status": statuses["signalp"]["source_run_status"],
            "signalp_observation_status": statuses["signalp"]["observation_status"],
            "deeploc_selected_mode": deep["run_mode"],
            "deeploc_prediction_label": deep["prediction_label"],
            "deeploc_probabilities_json": deep["probabilities_json"],
            "deeploc_sorting_signal": deep["sorting_signal"],
            "deeploc_membrane_type": deep.get("membrane_type", ""),
            "deeploc_input_truncated": deep["input_truncated"],
            "deeploc_input_segments": deep["input_segments"],
            "targetp_prediction_label": targetp["prediction_label"],
            "targetp_probabilities_json": targetp["probabilities_json"],
            "targetp_sorting_signal": targetp["sorting_signal"],
            "targetp_cleavage_site": targetp["cleavage_site"],
            "signalp_prediction_label": signalp["prediction_label"],
            "signalp_probabilities_json": signalp["probabilities_json"],
            "signalp_sorting_signal": signalp["sorting_signal"],
            "signalp_cleavage_site": signalp["cleavage_site"],
            "wolf_source_run_status": statuses["wolfpsort"]["source_run_status"],
            "wolf_observation_status": statuses["wolfpsort"]["observation_status"],
            "wolf_primary_raw": protein["wolf_primary_raw"],
            "wolf_primary_compartment": protein["wolf_primary_compartment"],
            "wolf_primary_score": protein["wolf_primary_score"],
            "wolf_all_scores": protein["wolf_all_scores"],
            "wolf_fallback_chunked": protein["wolf_fallback_chunked"],
            "wolf_fallback_chunk_count": protein["wolf_fallback_chunk_count"],
            "tmbed_source_run_status": statuses["tmbed"]["source_run_status"],
            "tmbed_observation_status": statuses["tmbed"]["observation_status"],
            "tmbed_signal_peptide": protein["tmbed_signal_peptide"],
            "tmbed_signal_segment": protein["tmbed_signal_segment"],
            "tmbed_alpha_tm_count": protein["tmbed_alpha_tm_count"],
            "tmbed_alpha_tm_segments": protein["tmbed_alpha_tm_segments"],
            "tmbed_beta_tm_count": protein["tmbed_beta_tm_count"],
            "tmbed_beta_tm_segments": protein["tmbed_beta_tm_segments"],
            "tmbed_any_tm": protein["tmbed_any_tm"],
            "tmbed_multipass": protein["tmbed_multipass"],
            "tmbed_chunked": protein["tmbed_chunked"],
            "tmbed_orientation_reliable": protein["tmbed_orientation_reliable"],
            "provisional_compartment": ";".join(sorted(deep_compartments)),
            "compartment_evidence_basis": compartment_basis,
            "compartment_consensus_status": compartment_status,
            "topology_evidence_basis": "deeploc_membrane_type+tmbed",
            "topology_consensus_status": topology_status,
            "authorization_gaps": "",
            "forced_review_gaps": ";".join(review_gaps),
            "conflict_count": str(len(rules)),
            "conflict_rule_ids": ";".join(rules),
            "localization_evidence_status": (
                "modern_conflict_requires_review" if rules
                else "modern_baseline_completed_not_activation_sufficient"
            ),
        })
    return rows


def _extract_gene_ids(text: str) -> set[str]:
    return set(re.findall(r"\bA\d+\b", text or ""))


def build_review_queue(
    root: Path,
    topology: Sequence[Mapping[str, str]],
    conflicts: Sequence[Mapping[str, str]],
    deeploc_review_rows: Mapping[str, Mapping[str, str]],
    targetp_review_rows: Mapping[str, Mapping[str, str]],
    frozen_review_ids: set[str] | None = None,
) -> list[dict[str, str]]:
    reasons: dict[str, set[str]] = defaultdict(set)
    priority: dict[str, str] = {}
    topology_by_id = {row["gene_id"]: row for row in topology}

    for row in read_tsv(root / "reports/hx308-localization/key_lipid_proteins.tsv"):
        reasons[row["gene_id"]].add("lipid_or_pufa_candidate")
        priority[row["gene_id"]] = "P1"
    for row in conflicts:
        reasons[row["gene_id"]].add("localization_conflict")
        priority[row["gene_id"]] = "P0" if row["severity"] == "high" else priority.get(
            row["gene_id"], "P1"
        )
    for row in topology:
        if as_bool(row["tmbed_any_tm"]):
            reasons[row["gene_id"]].add("transport_or_membrane_topology")
            priority.setdefault(row["gene_id"], "P1")

    for row in read_tsv(
        root / "reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv"
    ):
        gene_id = row["hx_gene_id"]
        reasons[gene_id].add("existing_gpr_or_complex_subunit")
        priority.setdefault(gene_id, "P1")

    priority_reactions = {
        row["reaction_id"]: row["priority"]
        for row in read_tsv(
            root / "reports/hx308-v02-baseline/v02_priority_backlog.tsv"
        )
        if row["priority"] in {"P0", "P1"}
    }
    model = load_json_model(
        root / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    )
    for reaction_id, reaction_priority in priority_reactions.items():
        if reaction_id not in model.reactions:
            continue
        for gene in model.reactions.get_by_id(reaction_id).genes:
            reasons[gene.id].add("p0_p1_existing_gpr")
            if reaction_priority == "P0" or gene.id not in priority:
                priority[gene.id] = reaction_priority

    for row in read_tsv(
        root / "reports/hx308-v02-baseline/v01_unresolved_registry.tsv"
    ):
        if row["v02_priority"] not in {"P0", "P1"}:
            continue
        for gene_id in _extract_gene_ids(row["proposed_gpr"]):
            reasons[gene_id].add("p0_p1_gpr_gap_or_activation_candidate")
            if row["v02_priority"] == "P0" or gene_id not in priority:
                priority[gene_id] = row["v02_priority"]

    for gene_id in frozen_review_ids or set():
        reasons[gene_id].add("frozen_baseline_review_set")
        priority.setdefault(gene_id, "P1")

    unknown = sorted(set(reasons) - set(topology_by_id))
    if unknown:
        raise ValueError(f"Review queue genes absent from frozen proteome: {unknown[:10]}")
    output: list[dict[str, str]] = []
    for gene_id in sorted(reasons):
        protein = topology_by_id[gene_id]
        deep_status = (
            "completed_accurate" if gene_id in deeploc_review_rows
            else "pending_accurate"
        )
        target_status = (
            "completed_long_output" if gene_id in targetp_review_rows
            else "pending_long_output"
        )
        output.append({
            "gene_id": gene_id,
            "review_reasons": ";".join(sorted(reasons[gene_id])),
            "highest_priority": priority.get(gene_id, "P1"),
            "modern_tool_requirement": "required_before_localization_sensitive_activation",
            "deeploc_required_mode": "High-quality (Accurate/Slow);Short output",
            "targetp_required_output": "Long output;Non-plant",
            "signalp_required_mode": "Slow;Short output;Eukarya",
            "current_compartment": protein["wolf_primary_compartment"],
            "current_tmbed_any_tm": protein["tmbed_any_tm"],
            "current_tmbed_signal_peptide": protein["tmbed_signal_peptide"],
            "deeploc_review_status": deep_status,
            "targetp_review_status": target_status,
            "signalp_review_status": "pending_slow_sequential_model_unavailable",
            "review_status": (
                "pending_signalp_slow_sequential_model_unavailable"
                if deep_status.startswith("completed") and target_status.startswith("completed")
                else "pending_required_review_modes"
            ),
        })
    return output


def build_run_ledger(
    policy: Mapping[str, Mapping[str, str]],
    status_crosswalk: Mapping[str, Mapping[str, str]],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for tool in MODERN_TOOLS + EXECUTED_TOOLS:
        item = policy[tool]
        canonical = status_crosswalk[item["raw_status"]]
        rows.append({
            "tool_id": tool,
            "selected_version": item["selected_version"],
            "source_family": item["source_family"],
            "raw_status": item["raw_status"],
            "source_run_status": canonical["source_run_status"],
            "observation_status": canonical["observation_status"],
            "available_for_scoring": canonical["available_for_scoring"],
            "authorized_for_local_run": item["authorized_for_local_run"],
            "executed": str(canonical["source_run_status"] == "completed").lower(),
            "protein_rows": str(PROTEIN_COUNT),
            "baseline_mode": item["full_baseline_mode"],
            "forced_review_mode": item["forced_review_mode"],
            "organism_mode": item["organism_mode"],
            "source_url": item["source_url"],
            "license_or_access_boundary": item["license_or_access_boundary"],
            "evidence_role": item["evidence_role"],
        })
    return rows


def validate_output_directory(root: Path, output_dir: Path) -> Path:
    allowed = (root.resolve() / "reports").resolve()
    resolved = output_dir.resolve()
    try:
        relative = resolved.relative_to(allowed)
    except ValueError as error:
        raise ValueError(
            f"Localization output must be inside {allowed}; observed {resolved}"
        ) from error
    if not relative.parts:
        raise ValueError("Localization output cannot be the reports root")
    return resolved


def _artifact(path: Path, root: Path, *, rows: int | None = None) -> dict[str, Any]:
    record: dict[str, Any] = {
        "path": str(path.relative_to(root)),
        "sha256": sha256(path),
        "bytes": path.stat().st_size,
    }
    if rows is not None:
        record["rows"] = rows
    return record


def _schema() -> dict[str, Any]:
    return {
        "schema_version": "ihx308-v0.2-localization-1",
        "freeze_date": FREEZE_DATE,
        "primary_keys": {
            "modern_raw": ["gene_id"],
            "consensus": ["gene_id"],
            "conflicts": ["conflict_id"],
            "review_queue": ["gene_id"],
            "run_ledger": ["tool_id"],
        },
        "canonical_states": {
            "source_run_status": [
                "completed", "not_run_unlicensed", "not_run_invalid_input",
                "not_run_out_of_scope", "failed_runtime",
            ],
            "observation_status": [
                "call", "support", "no_support", "hit", "no_hit", "no_call",
                "not_applicable",
            ],
            "localization_evidence_status": [
                "modern_baseline_completed_not_activation_sufficient",
                "modern_conflict_requires_review",
            ],
        },
        "missing_value_rule": "Empty strings are unavailable fields; NA is not emitted in generated tables.",
        "rules": [
            "not_run_unlicensed is unavailable evidence, never a biological negative or zero score.",
            "DeepLoc Fast, TargetP Non-plant and SignalP Fast/Eukarya are complete local baselines.",
            "DeepLoc middle truncation preserves both retained sequence segments and original length.",
            "SignalP slow_sequential is a forced-review gap only because its model is absent.",
            "Baseline completion alone does not clear localization-sensitive activation gates.",
        ],
        "raw_fields": list(RAW_FIELDS),
        "consensus_fields": list(CONSENSUS_FIELDS),
        "conflict_fields": list(CONFLICT_FIELDS),
        "review_fields": list(REVIEW_FIELDS),
        "run_ledger_fields": list(RUN_LEDGER_FIELDS),
    }


def _readme(counts: Mapping[str, Any]) -> str:
    return "\n".join([
        "# iHX308 v0.2 localization evidence freeze",
        "",
        f"Freeze date: `{FREEZE_DATE}`. Frozen proteome: **{counts['protein_count']:,} proteins**.",
        "",
        "DeepLoc 2.1 Fast, TargetP 2.0 Non-plant and SignalP 6.0i Fast/Eukarya "
        "have complete authorized local calls for every protein, alongside the earlier WoLF "
        "PSORT and TMbed evidence. HX308 sequences were never uploaded to third-party services.",
        "",
        "| Tool | Rows | Canonical run status | Observation status | Role |",
        "| --- | ---: | --- | --- | --- |",
        f"| DeepLoc 2.1 Fast | {counts['deeploc_rows']:,} | completed | call | compartment/membrane/sorting signal |",
        f"| TargetP 2.0 Non-plant | {counts['targetp_rows']:,} | completed | call | mitochondrial/secretory targeting |",
        f"| SignalP 6.0i Fast/Eukarya | {counts['signalp_rows']:,} | completed | call | signal peptide and cleavage |",
        f"| WoLF PSORT 0.2 | {counts['wolf_completed_rows']:,} | completed | call | provisional compartment |",
        f"| TMbed 1.0.2 | {counts['tmbed_completed_rows']:,} | completed | call | SP/TM topology |",
        "",
        "The three `*_raw.tsv` files preserve per-protein predictions, probabilities, modes, "
        "truncation metadata and external raw-output hashes. `source-results/` contains the "
        "normalized import layer, never licensed packages, weights, license text or holder data.",
        "",
        "SignalP slow_sequential remains pending because that model was not supplied. This is "
        "a forced-review-mode gap only; it does not change the completed SignalP Fast baseline "
        "to an unlicensed or unrun state.",
        "",
        f"The frozen forced-review queue contains **{counts['review_queue_proteins']:,} proteins** "
        f"and the rule-based conflict table contains **{counts['conflict_rows']:,} rows** across "
        f"**{counts['conflict_proteins']:,} proteins**. These are review priorities, not automatic "
        "rejections or activation decisions.",
        "",
        "## Reuse the external tool environments",
        "",
        "Set `GSMM_LICENSED_LOCALIZATION_RUNTIME` to the permission-restricted external runtime. "
        "The exact tool-to-environment, executable and CUDA mapping is frozen in "
        "`config/hx308_v02_localization_tool_envs.tsv`. The runner resumes completed batches "
        "by default and does not install a separate CUDA runtime.",
        "",
        "```bash",
        ".venv/modeling/bin/python scripts/run_hx308_v02_localization_tools.py check --tool deeploc-fast",
        ".venv/modeling/bin/python scripts/run_hx308_v02_localization_tools.py check --tool targetp",
        ".venv/modeling/bin/python scripts/run_hx308_v02_localization_tools.py check --tool signalp-fast",
        "```",
        "",
        "## Rebuild",
        "",
        "```bash",
        "./.venv/modeling/bin/python scripts/build_hx308_v02_localization.py",
        "```",
        "",
    ])


def build_localization_bundle(root: Path, output_dir: Path) -> dict[str, Any]:
    root = root.resolve()
    output_dir = validate_output_directory(root, output_dir)
    topology_path = root / "data/processed/hx308/localization/hx308_localization_topology.tsv"
    status_path = root / "config/hx308_v02_status_crosswalk.tsv"
    run_policy_path = root / "config/hx308_v02_localization_runs.tsv"
    conflict_policy_path = root / "config/hx308_v02_localization_conflict_rules.tsv"
    modern_conflict_policy_path = (
        root / "config/hx308_v02_localization_modern_conflict_rules.tsv"
    )
    source_inventory_path = root / "config/hx308_localization_sources.tsv"
    legacy_manifest_path = root / "reports/hx308-localization/output_manifest.tsv"
    source_result_paths = {
        "deeploc": output_dir / "source-results/deeploc-fast.tsv",
        "targetp": output_dir / "source-results/targetp.tsv",
        "signalp": output_dir / "source-results/signalp-fast.tsv",
    }
    deeploc_review_path = output_dir / "source-results/deeploc-accurate.tsv"
    targetp_review_path = output_dir / "source-results/targetp-long.tsv"

    topology = read_tsv(topology_path)
    validate_topology(topology)
    executed_evidence = verify_legacy_evidence_manifest(root, legacy_manifest_path)
    if executed_evidence["full_localization_topology"]["sha256"] != sha256(
        topology_path
    ):
        raise ValueError("Topology hash differs from the executed-evidence manifest")
    status_crosswalk = load_status_crosswalk(status_path)
    policy = load_run_policy(run_policy_path, status_crosswalk)
    source_inventory = map_source_inventory(read_tsv(source_inventory_path))
    raw_rows = {
        tool: load_completed_rows(
            topology, policy[tool], status_crosswalk[policy[tool]["raw_status"]],
            source_result_paths[tool],
        )
        for tool in MODERN_TOOLS
    }
    modern_rows = {
        tool: {row["gene_id"]: row for row in rows}
        for tool, rows in raw_rows.items()
    }
    deeploc_review_rows = load_review_results(deeploc_review_path)
    targetp_review_rows = load_review_results(targetp_review_path)
    legacy_rules = load_conflict_rules(conflict_policy_path)
    modern_conflict_rules = load_modern_conflict_rules(modern_conflict_policy_path)
    baseline_conflicts = build_conflicts(topology, legacy_rules, modern_rows)
    baseline_conflicts.extend(build_modern_conflicts(
        topology, modern_rows, {}, modern_conflict_rules,
    ))
    baseline_conflicts.sort(key=lambda row: (row["gene_id"], row["rule_id"]))
    conflicts = build_conflicts(
        topology, legacy_rules, modern_rows, deeploc_review_rows
    )
    conflicts.extend(build_modern_conflicts(
        topology, modern_rows, deeploc_review_rows, modern_conflict_rules,
    ))
    conflicts.sort(key=lambda row: (row["gene_id"], row["rule_id"]))
    review_queue = build_review_queue(
        root, topology, baseline_conflicts, deeploc_review_rows, targetp_review_rows,
        set(deeploc_review_rows) | set(targetp_review_rows),
    )
    consensus = build_consensus(
        topology, policy, status_crosswalk, conflicts, modern_rows,
        deeploc_review_rows, targetp_review_rows,
        {row["gene_id"] for row in review_queue},
    )
    run_ledger = build_run_ledger(policy, status_crosswalk)

    if any(len(rows) != PROTEIN_COUNT for rows in raw_rows.values()):
        raise ValueError("A modern-tool raw ledger does not cover the frozen proteome")
    expected_ids = {row["gene_id"] for row in topology}
    for tool, rows in raw_rows.items():
        if {row["gene_id"] for row in rows} != expected_ids:
            raise ValueError(f"{tool}: gene IDs differ from the frozen proteome")
    if {row["gene_id"] for row in consensus} != expected_ids:
        raise ValueError("Consensus gene IDs differ from the frozen proteome")

    output_dir.mkdir(parents=True, exist_ok=True)
    raw_paths = {
        tool: output_dir / f"{tool}_raw.tsv" for tool in MODERN_TOOLS
    }
    for tool in MODERN_TOOLS:
        write_tsv(raw_paths[tool], RAW_FIELDS, raw_rows[tool])
    crosswalk_output = output_dir / "localization_status_crosswalk.tsv"
    status_rows = read_tsv(status_path)
    write_tsv(crosswalk_output, tuple(status_rows[0]), status_rows)
    consensus_path = output_dir / "localization_consensus.tsv"
    conflict_path = output_dir / "localization_conflicts.tsv"
    review_path = output_dir / "localization_review_queue.tsv"
    run_ledger_path = output_dir / "localization_source_run_ledger.tsv"
    schema_path = output_dir / "localization_schema.json"
    readme_path = output_dir / "README.md"
    write_tsv(consensus_path, CONSENSUS_FIELDS, consensus)
    write_tsv(conflict_path, CONFLICT_FIELDS, conflicts)
    write_tsv(review_path, REVIEW_FIELDS, review_queue)
    write_tsv(run_ledger_path, RUN_LEDGER_FIELDS, run_ledger)
    write_json(schema_path, _schema())

    conflict_counts = Counter(row["rule_id"] for row in conflicts)
    counts: dict[str, Any] = {
        "protein_count": PROTEIN_COUNT,
        "deeploc_rows": len(raw_rows["deeploc"]),
        "targetp_rows": len(raw_rows["targetp"]),
        "signalp_rows": len(raw_rows["signalp"]),
        "modern_completed_baseline_rows": sum(map(len, raw_rows.values())),
        "deeploc_accurate_review_rows": len(deeploc_review_rows),
        "targetp_long_review_rows": len(targetp_review_rows),
        "signalp_slow_review_rows": 0,
        "wolf_completed_rows": PROTEIN_COUNT,
        "tmbed_completed_rows": PROTEIN_COUNT,
        "deeploc_fast_middle_truncation_required": sum(
            int(row["protein_length"]) > 1022 for row in topology
        ),
        "deeploc_slow_middle_truncation_required": sum(
            int(row["protein_length"]) > 4000 for row in topology
        ),
        "tmbed_signal_peptides": sum(as_bool(row["tmbed_signal_peptide"]) for row in topology),
        "tmbed_any_tm": sum(as_bool(row["tmbed_any_tm"]) for row in topology),
        "tmbed_multipass": sum(as_bool(row["tmbed_multipass"]) for row in topology),
        "conflict_rows": len(conflicts),
        "conflict_proteins": len({row["gene_id"] for row in conflicts}),
        "conflicts_by_rule": dict(sorted(conflict_counts.items())),
        "review_queue_basis_conflict_rows": len(baseline_conflicts),
        "review_queue_basis_conflict_proteins": len({
            row["gene_id"] for row in baseline_conflicts
        }),
        "review_queue_frozen_execution_rows": len(
            set(deeploc_review_rows) | set(targetp_review_rows)
        ),
        "review_queue_proteins": len(review_queue),
        "deeploc_accurate_review_missing": sum(
            row["gene_id"] not in deeploc_review_rows for row in review_queue
        ),
        "targetp_long_review_missing": sum(
            row["gene_id"] not in targetp_review_rows for row in review_queue
        ),
        "signalp_slow_review_missing": len(review_queue),
    }
    readme_path.write_text(_readme(counts), encoding="utf-8")

    manifest_path = output_dir / "localization_manifest.json"
    manifest: dict[str, Any] = {
        "schema_version": "ihx308-v0.2-localization-manifest-1",
        "created": FREEZE_DATE,
        "qa_status": (
            "PASS_WITH_DECLARED_SIGNALP_SLOW_MODEL_GAP"
            if counts["deeploc_accurate_review_missing"] == 0
            and counts["targetp_long_review_missing"] == 0
            else "PASS_BASELINES_WITH_PENDING_FORCED_REVIEW_MODES"
        ),
        "build_command": "./.venv/modeling/bin/python scripts/build_hx308_v02_localization.py",
        "counts": counts,
        "tool_versions": {
            "python": platform.python_version(),
            "cobra": importlib.metadata.version("cobra"),
        },
        "inputs": {
            "topology": _artifact(topology_path, root, rows=PROTEIN_COUNT),
            "status_crosswalk": _artifact(status_path, root, rows=len(status_rows)),
            "run_policy": _artifact(run_policy_path, root, rows=len(policy)),
            "conflict_policy": _artifact(
                conflict_policy_path, root, rows=len(load_conflict_rules(conflict_policy_path))
            ),
            "modern_conflict_policy": _artifact(
                modern_conflict_policy_path, root,
                rows=len(load_modern_conflict_rules(modern_conflict_policy_path)),
            ),
            "tool_environment_map": _artifact(
                root / "config/hx308_v02_localization_tool_envs.tsv", root,
                rows=len(read_tsv(root / "config/hx308_v02_localization_tool_envs.tsv")),
            ),
            "licensed_package_acceptance": _artifact(
                output_dir / "licensed_package_acceptance.json", root
            ),
            "source_inventory": _artifact(
                source_inventory_path, root, rows=len(read_tsv(source_inventory_path))
            ),
            "legacy_output_manifest": _artifact(
                legacy_manifest_path, root, rows=len(read_tsv(legacy_manifest_path))
            ),
        },
        "executed_evidence": executed_evidence,
        "normalized_source_results": {
            **{
                f"{tool}_baseline": _artifact(
                    source_result_paths[tool], root, rows=PROTEIN_COUNT
                )
                for tool in MODERN_TOOLS
            },
            **{
                f"{tool}_baseline_manifest": _artifact(
                    source_result_paths[tool].with_suffix(".manifest.json"), root
                )
                for tool in MODERN_TOOLS
            },
            **(
                {"deeploc_accurate_review": _artifact(
                    deeploc_review_path, root, rows=len(deeploc_review_rows)
                )} if deeploc_review_path.is_file() else {}
            ),
            **(
                {"deeploc_accurate_review_manifest": _artifact(
                    deeploc_review_path.with_suffix(".manifest.json"), root
                )} if deeploc_review_path.is_file() else {}
            ),
            **(
                {"targetp_long_review": _artifact(
                    targetp_review_path, root, rows=len(targetp_review_rows)
                )} if targetp_review_path.is_file() else {}
            ),
            **(
                {"targetp_long_review_manifest": _artifact(
                    targetp_review_path.with_suffix(".manifest.json"), root
                )} if targetp_review_path.is_file() else {}
            ),
        },
        "source_boundaries": {
            tool: {
                "selected_version": policy[tool]["selected_version"],
                "source_url": policy[tool]["source_url"],
                "license_or_access_boundary": policy[tool]["license_or_access_boundary"],
                "source_run_status": status_crosswalk[policy[tool]["raw_status"]][
                    "source_run_status"
                ],
                "inventory_status": source_inventory[tool]["status"],
                "access_date": source_inventory[tool]["access_date"],
            }
            for tool in MODERN_TOOLS + EXECUTED_TOOLS
        },
        "artifacts": {},
    }
    write_json(manifest_path, manifest)
    manifest["artifacts"] = {
        **{
            f"{tool}_raw": _artifact(raw_paths[tool], root, rows=PROTEIN_COUNT)
            for tool in MODERN_TOOLS
        },
        "status_crosswalk": _artifact(
            crosswalk_output, root, rows=len(status_rows)
        ),
        "consensus": _artifact(consensus_path, root, rows=PROTEIN_COUNT),
        "conflicts": _artifact(conflict_path, root, rows=len(conflicts)),
        "review_queue": _artifact(review_path, root, rows=len(review_queue)),
        "source_run_ledger": _artifact(run_ledger_path, root, rows=len(run_ledger)),
        "schema": _artifact(schema_path, root),
        "readme": _artifact(readme_path, root),
    }
    write_json(manifest_path, manifest)
    return manifest
