"""Build the auditable iHX308 v0.2 evidence, mining, and status bundle.

The builder keeps source availability separate from biological support.  It
scores gene--reaction support and reaction existence independently, collapses
correlated source families, and never turns an unavailable structure or
licensed localization tool into a negative observation.
"""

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
GENE_GROUPS = ("E_evolution", "E_structure", "E_function", "E_mechanism", "E_context")
REACTION_GROUPS = (
    "R_species", "R_phylogeny", "R_pathway_context",
    "R_reference_consensus", "R_mechanism",
)

GENE_FIELDS = (
    "evidence_id", "reaction_id", "reaction_name", "gene_id", "priority",
    "target_modules", "candidate_origins", "accepted_current_leaf",
    "current_full_gpr_member", "template_leaf_ids", "template_models",
    "source_records", "atomic_evidence_ids",
    *tuple(
        field
        for group in GENE_GROUPS
        for field in (
            f"{group}_source_run_status", f"{group}_observation_status",
            f"A_{group[2:].lower()}", group, f"{group}_rule_id",
            f"{group}_source_family", f"{group}_evidence_label",
        )
    ),
    "C_gene", "S_observed", "S_effective", "P_conflict",
    "penalty_evidence_ids", "S_gene_final", "gene_grade",
    "coverage_limited", "independent_support_groups", "hard_gate_status",
    "hard_gate_reasons", "gene_support_recommendation", "review_status",
)

REACTION_FIELDS = (
    "reaction_evidence_id", "reaction_id", "reaction_name", "priority",
    "target_modules", "v01_simulation_status", "modeling_construct",
    "reaction_score_status",
    *tuple(
        field
        for group in REACTION_GROUPS
        for field in (
            f"{group}_source_run_status", f"{group}_observation_status",
            f"A_{group[2:].lower()}", group, f"{group}_rule_id",
            f"{group}_source_family", f"{group}_evidence_label",
        )
    ),
    "C_reaction", "S_reaction_observed", "S_reaction_effective",
    "P_reaction_conflict", "penalty_evidence_ids", "atomic_evidence_ids",
    "S_reaction_final",
    "independent_support_groups", "direct_species_override",
    "hard_gate_status", "hard_gate_reasons", "reaction_support_recommendation",
    "review_status",
)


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
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _bool(value: str) -> bool:
    return value.strip().lower() == "true"


def _fmt(value: float | None) -> str:
    return "" if value is None else f"{value:.6f}"


def _best_label(values: Iterable[str], order: Sequence[str]) -> str:
    observed = set(values)
    return next((item for item in order if item in observed), "")


def load_weights(path: Path, domain: str) -> dict[str, float]:
    rows = [row for row in read_tsv(path) if row["score_domain"] == domain]
    weights = {row["group_id"]: float(row["weight"]) for row in rows}
    expected = set(GENE_GROUPS if domain == "gene" else REACTION_GROUPS)
    if set(weights) != expected or abs(sum(weights.values()) - 1.0) > 1e-9:
        raise ValueError(f"Invalid {domain} score weights")
    return weights


def load_label_rules(path: Path) -> dict[tuple[str, str], list[dict[str, str]]]:
    rules: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(path):
        if row["availability"] not in {"0", "1"}:
            raise ValueError(f"Invalid availability in {row['rule_id']}")
        if row["availability"] == "1" and row["score"] not in {
            "0.00", "0.25", "0.50", "0.75", "1.00",
        }:
            raise ValueError(f"Invalid discrete score in {row['rule_id']}")
        if row["source_run_status"] not in {"completed", "not_run_out_of_scope"}:
            raise ValueError(f"Invalid source status in {row['rule_id']}")
        if row["observation_status"] not in {
            "support", "no_support", "no_hit", "conflict", "not_applicable",
        }:
            raise ValueError(f"Invalid observation status in {row['rule_id']}")
        if row["availability"] == "1" and row["source_run_status"] != "completed":
            raise ValueError(f"Available evidence must come from a completed source: {row['rule_id']}")
        if row["availability"] == "0" and row["score"]:
            raise ValueError(f"Evidence excluded from coverage must be unscored: {row['rule_id']}")
        if row["source_run_status"] != "completed" and (
            row["availability"] != "0" or row["observation_status"] != "not_applicable"
        ):
            raise ValueError(f"An unrun source must be unavailable and not applicable: {row['rule_id']}")
        if row["observation_status"] == "no_hit" and (
            row["source_run_status"] != "completed"
            or row["availability"] != "0"
            or row["score"]
        ):
            raise ValueError(f"Completed no-hit evidence must be unscored and excluded from coverage: {row['rule_id']}")
        re.compile(row["match_pattern"])
        rules[(row["score_domain"], row["group_id"])].append(row)
    for key in rules:
        rules[key].sort(key=lambda row: int(row["priority"]))
    expected = {
        *(('gene', group) for group in GENE_GROUPS),
        *(('reaction', group) for group in REACTION_GROUPS),
    }
    if set(rules) != expected:
        raise ValueError("Evidence label rules do not cover every score group")
    return dict(rules)


def apply_rule(
    rules: Mapping[tuple[str, str], Sequence[Mapping[str, str]]],
    domain: str,
    group: str,
    label: str,
) -> dict[str, str]:
    matches = [row for row in rules[(domain, group)] if re.search(row["match_pattern"], label)]
    if not matches:
        raise ValueError(f"No {domain}/{group} evidence rule matched {label!r}")
    row = matches[0]
    return {
        "source_run_status": row["source_run_status"],
        "observation_status": row["observation_status"],
        "availability": row["availability"],
        "score": row["score"],
        "rule_id": row["rule_id"],
        "source_family": row["source_family"],
        "evidence_label": label,
    }


def _score_record(
    domain: str,
    groups: Sequence[str],
    labels: Mapping[str, str],
    rules: Mapping[tuple[str, str], Sequence[Mapping[str, str]]],
    weights: Mapping[str, float],
    penalty: float,
) -> tuple[dict[str, str], float, float | None, float, float]:
    result: dict[str, str] = {}
    coverage = 0.0
    effective = 0.0
    for group in groups:
        applied = apply_rule(rules, domain, group, labels[group])
        suffix = group[2:].lower()
        result[f"{group}_source_run_status"] = applied["source_run_status"]
        result[f"{group}_observation_status"] = applied["observation_status"]
        result[f"A_{suffix}"] = applied["availability"]
        result[group] = applied["score"]
        result[f"{group}_rule_id"] = applied["rule_id"]
        result[f"{group}_source_family"] = applied["source_family"]
        result[f"{group}_evidence_label"] = applied["evidence_label"]
        if applied["availability"] == "1":
            coverage += weights[group]
            effective += weights[group] * float(applied["score"])
    observed = effective / coverage if coverage else None
    final = max(0.0, min(1.0, effective - penalty))
    return result, coverage, observed, effective, final


def _grade(final: float, coverage: float, observed: float | None) -> tuple[str, str]:
    # Weighted sums can land infinitesimally below a declared policy boundary
    # (for example 0.7999999999999999 instead of 0.80).  Grade against the
    # serialized-policy precision so the limitation flag is deterministic and
    # agrees with the values exposed in the evidence matrix.
    coverage_cmp = round(coverage, 12)
    observed_cmp = round(observed, 12) if observed is not None else None
    final_cmp = round(final, 12)
    limited = bool(
        observed_cmp is not None
        and (
            (observed_cmp >= 0.80 and coverage_cmp < 0.80)
            or (observed_cmp >= 0.65 and coverage_cmp < 0.65)
        )
    )
    if final_cmp >= 0.80 and coverage_cmp >= 0.80:
        return "A", "false"
    if final_cmp >= 0.65 and coverage_cmp >= 0.65:
        return "B", "false"
    if final_cmp >= 0.45:
        return "C", "true" if limited else "false"
    return "D", "true" if limited else "false"


def _normalize_compartments(value: str) -> set[str]:
    mapping = {
        "cytosol": "c", "mitochondrion": "m", "peroxisome": "x",
        "endoplasmic_reticulum": "r", "extracellular": "e",
        "plasma_membrane": "e", "nucleus": "n", "golgi": "g",
        "lysosome": "l", "vacuole": "v", "plastid": "p",
    }
    return {
        mapping.get(item, item)
        for item in value.split(";")
        if item
    }


def validate_localization_bundle(root: Path) -> dict[str, Any]:
    report = root / "reports/hx308-v02-localization"
    manifest_path = report / "localization_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    counts = manifest["counts"]
    if manifest["qa_status"] != "PASS_WITH_DECLARED_SIGNALP_SLOW_MODEL_GAP":
        raise ValueError("Final localization bundle has not passed its declared-gap gate")
    if (
        counts["protein_count"] != 9326
        or counts["modern_completed_baseline_rows"] != 3 * 9326
        or counts["deeploc_accurate_review_missing"] != 0
        or counts["targetp_long_review_missing"] != 0
    ):
        raise ValueError("Final localization bundle does not have complete required coverage")
    consensus_path = report / "localization_consensus.tsv"
    consensus_record = manifest["artifacts"]["consensus"]
    if (
        consensus_record["sha256"] != sha256(consensus_path)
        or consensus_record["bytes"] != consensus_path.stat().st_size
    ):
        raise ValueError("Localization consensus differs from its frozen manifest")
    rows = read_tsv(consensus_path)
    if len(rows) != 9326 or len({row["gene_id"] for row in rows}) != 9326:
        raise ValueError("Localization consensus does not cover the frozen proteome")
    if any(
        row[f"{tool}_source_run_status"] != "completed"
        for row in rows
        for tool in ("deeploc", "targetp", "signalp")
    ):
        raise ValueError("Modern localization baseline is not completed for every protein")
    if any(row["authorization_gaps"] for row in rows):
        raise ValueError("Final localization consensus still contains authorization gaps")
    return manifest


def _resolve_candidate_rows(
    baseline: Sequence[Mapping[str, str]],
    candidate_rows: Sequence[Mapping[str, str]],
) -> tuple[list[tuple[Mapping[str, str], str, int]], list[dict[str, str]]]:
    """Resolve template evidence without collapsing one cluster onto one reaction.

    Exact template-model/reaction provenance is preferred.  A cluster fallback is
    permitted only when that cluster contains one canonical reaction.  Ambiguous
    cluster evidence stays explicitly cluster-level and is never scored against an
    arbitrary compartment-specific reaction.
    """

    by_source: dict[tuple[str, str], list[Mapping[str, str]]] = defaultdict(list)
    by_cluster: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in baseline:
        by_source[(row["source_model"], row["source_reaction_id"])].append(row)
        if row["reaction_cluster_id"]:
            by_cluster[row["reaction_cluster_id"]].append(row)
    resolved: list[tuple[Mapping[str, str], str, int]] = []
    unresolved: list[dict[str, str]] = []
    for row_number, row in enumerate(candidate_rows, 2):
        direct = by_source.get((row["template_model"], row["template_reaction_id"]), [])
        cluster = by_cluster.get(row["reaction_cluster_id"], [])
        candidates = direct if len(direct) == 1 else cluster if len(cluster) == 1 else []
        if candidates:
            resolved.append((row, candidates[0]["reaction_id"], row_number))
            continue
        unresolved.append({
            "cluster_evidence_id": f"CGE{len(unresolved) + 1:06d}",
            "reaction_cluster_id": row["reaction_cluster_id"],
            "template_model": row["template_model"],
            "template_reaction_id": row["template_reaction_id"],
            "gene_id": row["hx_gene_id"],
            "candidate_reaction_ids": ";".join(sorted(item["reaction_id"] for item in cluster)),
            "candidate_compartments": ";".join(sorted({item["compartments"] for item in cluster})),
            "mapping_status": "cluster_level_not_scored",
            "atomic_evidence_id": "",
            "source_record_locator": (
                "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv"
                f"#row={row_number}"
            ),
            "rationale": "Template provenance did not identify one canonical reaction; cluster evidence is retained without compartment assignment.",
        })
    return resolved, unresolved


def _aggregate_gene_candidates(
    baseline: Sequence[Mapping[str, str]],
    leaf_rows: Sequence[Mapping[str, str]],
    candidate_rows: Sequence[Mapping[str, str]],
    full: Any,
) -> tuple[dict[tuple[str, str], dict[str, Any]], list[dict[str, str]]]:
    records: dict[tuple[str, str], dict[str, Any]] = {}

    def record(reaction_id: str, gene_id: str) -> dict[str, Any]:
        key = (reaction_id, gene_id)
        if key not in records:
            records[key] = {
                "reaction_id": reaction_id, "gene_id": gene_id,
                "leaf": [], "candidate": [], "current": False,
            }
        return records[key]

    full_ids = {reaction.id for reaction in full.reactions}
    for row in leaf_rows:
        if row["reaction_id"] in full_ids and row["hx_gene_id"]:
            record(row["reaction_id"], row["hx_gene_id"])["leaf"].append(row)
    resolved_candidates, unresolved = _resolve_candidate_rows(baseline, candidate_rows)
    for row, reaction_id, _ in resolved_candidates:
        if reaction_id and row["hx_gene_id"]:
            record(reaction_id, row["hx_gene_id"])["candidate"].append(row)
    for reaction in full.reactions:
        for gene in reaction.genes:
            record(reaction.id, gene.id)["current"] = True
    return records, unresolved


def build_gene_matrix(
    root: Path,
    baseline: Sequence[Mapping[str, str]],
    full: Any,
    rules: Mapping[tuple[str, str], Sequence[Mapping[str, str]]],
    weights: Mapping[str, float],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    leaf_path = root / "reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv"
    candidate_path = root / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv"
    leaf_rows = read_tsv(leaf_path)
    candidate_rows = read_tsv(candidate_path)
    candidates, unresolved_clusters = _aggregate_gene_candidates(
        baseline, leaf_rows, candidate_rows, full
    )
    baseline_by_id = {row["reaction_id"]: row for row in baseline}
    localization = {
        row["gene_id"]: row
        for row in read_tsv(root / "reports/hx308-v02-localization/localization_consensus.tsv")
    }
    ko_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(root / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv"):
        ko_by_gene[row["gene_id"]].append(row)
    swiss = {
        row["gene_id"]: row
        for row in read_tsv(root / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv")
    }
    gene_models = {
        row["gene_id"]: row
        for row in read_tsv(root / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    }
    reaction_by_id = {reaction.id: reaction for reaction in full.reactions}
    rows: list[dict[str, str]] = []
    for index, key in enumerate(sorted(candidates), 1):
        item = candidates[key]
        reaction_id, gene_id = key
        leaf = item["leaf"]
        external = item["candidate"]
        accepted = any(_bool(row["accepted_for_leaf"]) for row in leaf)
        rbh = any(_bool(row["rbh_convergence"]) for row in leaf)
        independent = max((int(row["independent_evidence_count"] or 0) for row in leaf), default=0)
        orthology_quality = _best_label(
            [row["orthology_quality_tier"] for row in external],
            ("high_coverage", "partial_or_low_identity", "partial_fragment", "low_coverage"),
        )
        if not orthology_quality and leaf:
            orthology_quality = "high_coverage" if rbh else "partial_or_low_identity"
        expected_kos = {
            ko
            for source_row in [*leaf, *external]
            for field in ("ko_ids", "template_leaf_ko_ids", "hx_ko_id")
            for ko in source_row.get(field, "").split(";")
            if ko
        }
        observed_kos = {row["ko_id"] for row in ko_by_gene.get(gene_id, [])}
        ko_present = bool(expected_kos & observed_kos) or bool(
            any(row["hx_ko_id"] for row in external)
        )
        eggnog = _best_label(
            [row["eggnog_class"] for row in leaf],
            ("exact_concordance", "partial_concordance", "consensus_only_gene", "disjoint_conflict"),
        )
        swiss_class = _best_label(
            [
                row["swissprot_class"]
                for row in leaf
                if row["swissprot_function_match"].startswith("true")
            ]
            + [row["swissprot_evidence_class"] for row in external],
            ("strong_full_like", "remote_full_length_candidate", "partial_fragment_or_fusion_candidate", "weak_or_ambiguous"),
        )
        interpro_match = any(row["interpro_function_match"].startswith("true") for row in leaf)
        gene_model = gene_models.get(gene_id, {})
        loc = localization.get(gene_id, {})
        hard_localization = any(row["hard_exclusion"] == "reaction_compartment_not_supported" for row in leaf)
        loc_label = _best_label(
            [row["localization_gate"] for row in leaf],
            (
                "positive_mitochondrial_membrane_topology", "positive_mitochondrial_wolf",
                "positive_peroxisomal_wolf", "extracellular_plus_signal_peptide",
                "positive_cell_boundary_topology", "cytosolic_no_strong_conflict",
            ),
        )
        reaction_compartments = reaction_by_id[reaction_id].compartments
        predicted_compartments = (
            _normalize_compartments(loc["provisional_compartment"]) if loc else set()
        )
        provisional_match = bool(predicted_compartments & reaction_compartments)
        independent_label = "3plus" if independent >= 3 else "2plus" if independent >= 2 else str(independent)
        evolution_label = (
            f"rbh=true;independent_count={independent_label}" if rbh
            else f"leaf_independent_count={independent_label}" if leaf and independent >= 2
            else f"candidate=true;orthology_quality={orthology_quality}"
            if orthology_quality else "completed_no_hit"
        )
        function_label = (
            f"ko={'present' if ko_present else 'absent'};eggnog={eggnog};swissprot={swiss_class}"
            if ko_present or eggnog else
            f"swissprot={swiss_class}" if swiss_class else "completed_no_hit"
        )
        if gene_model:
            mechanism_label = (
                f"gene_model={gene_model['classification']};domain_support="
                f"{'true' if gene_model['domain_evidence'] else 'false'}"
            )
        elif interpro_match:
            mechanism_label = "interpro_match=true"
        elif leaf and any(row["interpro_function_match"] for row in leaf):
            mechanism_label = "interpro_completed_no_reaction_support"
        else:
            mechanism_label = "completed_no_hit"
        if hard_localization:
            context_label = "hard_localization_conflict=true"
        elif (
            provisional_match
            and loc.get("compartment_consensus_status") == "supported_modern_legacy"
        ):
            context_label = "modern_legacy_compartment_match=true"
        elif loc_label and loc and not provisional_match:
            context_label = "legacy_support_modern_compartment_conflict=true"
        elif provisional_match:
            context_label = "modern_compartment_match=true"
        elif loc:
            context_label = "modern_compartment_no_support=true"
        elif loc_label:
            context_label = f"localization={loc_label}"
        else:
            context_label = "completed_no_hit"
        labels = {
            "E_evolution": evolution_label,
            "E_structure": "not_run_out_of_scope",
            "E_function": function_label,
            "E_mechanism": mechanism_label,
            "E_context": context_label,
        }
        penalties: list[tuple[str, float]] = []
        risks = {row["gene_model_risk"] for row in leaf if row["gene_model_risk"]}
        if risks or gene_model.get("classification", "") in {"likely_truncated_gene_model", "likely_false_fusion"}:
            penalties.append((f"PGENE_MODEL:{gene_id}", 0.10))
        conflict_count = int(loc.get("conflict_count", "0") or 0)
        if conflict_count:
            penalties.append((f"PLOCALIZATION:{gene_id}", min(0.10, 0.05 * conflict_count)))
        # A paralog penalty is admissible only when an exact source record carries
        # the low-quality tier.  The non-RBH leaf fallback is useful as a cautious
        # evidence label, but it is not itself a reaction-specific conflict and
        # therefore must not silently create a penalty without an atomic FK.
        if any(
            source_row["orthology_quality_tier"]
            in {"partial_or_low_identity", "partial_fragment", "low_coverage"}
            for source_row in external
        ):
            penalties.append((f"PPARALOG:{reaction_id}:{gene_id}", 0.05))
        penalty = min(0.30, sum(value for _, value in penalties))
        scored, coverage, observed, effective, final = _score_record(
            "gene", GENE_GROUPS, labels, rules, weights, penalty
        )
        grade, limited = _grade(final, coverage, observed)
        hard_reasons = sorted({row["hard_exclusion"] for row in leaf if row["hard_exclusion"]})
        hard_status = "fail" if hard_reasons else "pass"
        independent_groups = sum(
            scored[f"A_{group[2:].lower()}"] == "1" and float(scored[group] or 0) >= 0.50
            for group in GENE_GROUPS
        )
        recommendation = (
            "suggest_supported_manual_review"
            if grade in {"A", "B"} and independent_groups >= 2 and hard_status == "pass"
            else "candidate_only"
        )
        base = baseline_by_id[reaction_id]
        origins = []
        if leaf:
            origins.append("comprehensive_leaf_audit")
        if external:
            origins.append("multimodel_candidate_ledger")
        if item["current"]:
            origins.append("v01_full_gpr")
        source_records = []
        if leaf:
            source_records.append(f"{leaf_path.relative_to(root)}#{reaction_id}:{gene_id}")
        if external:
            source_records.append(f"{candidate_path.relative_to(root)}#{reaction_id}:{gene_id}")
        row = {
            "evidence_id": f"GEV{index:06d}", "reaction_id": reaction_id,
            "reaction_name": base["name"], "gene_id": gene_id,
            "priority": base["priority"], "target_modules": base["target_modules"],
            "candidate_origins": ";".join(origins),
            "accepted_current_leaf": str(accepted).lower(),
            "current_full_gpr_member": str(bool(item["current"])).lower(),
            "template_leaf_ids": ";".join(sorted({row["template_leaf_id"] for row in [*leaf, *external] if row["template_leaf_id"]})),
            "template_models": ";".join(sorted({row["template_model"] for row in external if row["template_model"]})),
            "source_records": ";".join(source_records),
            "atomic_evidence_ids": "",
            **scored,
            "C_gene": _fmt(coverage), "S_observed": _fmt(observed),
            "S_effective": _fmt(effective), "P_conflict": _fmt(penalty),
            "penalty_evidence_ids": ";".join(identifier for identifier, _ in penalties),
            "S_gene_final": _fmt(final), "gene_grade": grade,
            "coverage_limited": limited,
            "independent_support_groups": str(independent_groups),
            "hard_gate_status": hard_status,
            "hard_gate_reasons": ";".join(hard_reasons),
            "gene_support_recommendation": recommendation,
            "review_status": "scored_requires_manual_decision",
        }
        rows.append(row)
    return rows, unresolved_clusters


def _reference_support(root: Path) -> tuple[dict[str, set[str]], dict[str, set[str]], dict[str, int]]:
    registry = {
        row["reference_id"]: row
        for row in read_tsv(root / "reports/hx308-v02-reference-models/reference_model_registry.tsv")
    }
    all_families: dict[str, set[str]] = defaultdict(set)
    close_families: dict[str, set[str]] = defaultdict(set)
    direction_conflicts: Counter[str] = Counter()
    for row in read_tsv(root / "reports/hx308-v02-blueprint-crosswalk/reaction_crosswalk.tsv"):
        if row["mapping_status"] != "exact_stoichiometry" or not row["hx308_reaction_id"]:
            continue
        family = registry[row["reference_id"]]["source_family"]
        all_families[row["hx308_reaction_id"]].add(family)
        if registry[row["reference_id"]]["reference_tier"] == "1":
            close_families[row["hx308_reaction_id"]].add(family)
        if row["direction_status"] != "consistent":
            direction_conflicts[row["hx308_reaction_id"]] += 1
    return all_families, close_families, dict(direction_conflicts)


def build_reaction_matrix(
    root: Path,
    baseline: Sequence[Mapping[str, str]],
    rules: Mapping[tuple[str, str], Sequence[Mapping[str, str]]],
    weights: Mapping[str, float],
) -> list[dict[str, str]]:
    families, _, direction_conflicts = _reference_support(root)
    rows: list[dict[str, str]] = []
    for index, base in enumerate(sorted(baseline, key=lambda row: row["reaction_id"]), 1):
        reaction_id = base["reaction_id"]
        modeling = _bool(base["modeling_construct"])
        if modeling:
            labels = {group: "not_applicable_modeling_construct" for group in REACTION_GROUPS}
            scored = {}
            for group in REACTION_GROUPS:
                suffix = group[2:].lower()
                scored.update({
                    f"{group}_source_run_status": "not_run_out_of_scope",
                    f"{group}_observation_status": "not_applicable",
                    f"A_{suffix}": "0", group: "", f"{group}_rule_id": "",
                    f"{group}_source_family": "modeling_role_gate",
                    f"{group}_evidence_label": labels[group],
                })
            row = {
                "reaction_evidence_id": f"REV{index:06d}", "reaction_id": reaction_id,
                "reaction_name": base["name"], "priority": base["priority"],
                "target_modules": base["target_modules"],
                "v01_simulation_status": base["simulation_status"],
                "modeling_construct": "true",
                "reaction_score_status": "not_applicable_modeling_construct",
                **scored, "C_reaction": "", "S_reaction_observed": "",
                "S_reaction_effective": "", "P_reaction_conflict": "",
                "penalty_evidence_ids": "", "atomic_evidence_ids": "",
                "S_reaction_final": "",
                "independent_support_groups": "0", "direct_species_override": "false",
                "hard_gate_status": "not_applicable_modeling_role_gate",
                "hard_gate_reasons": "see_modeling_construct_gate",
                "reaction_support_recommendation": "use_modeling_role_gate",
                "review_status": "scored_as_modeling_construct",
            }
            rows.append(row)
            continue
        reference_count = len(families.get(reaction_id, set()))
        reference_label = (
            "reference_family_count=3plus" if reference_count >= 3
            else f"reference_family_count={reference_count}"
        )
        mass = base["mass_balance_status"]
        charge = base["charge_balance_status"]
        labels = {
            "R_species": "not_run_out_of_scope",
            "R_phylogeny": "not_run_out_of_scope",
            "R_pathway_context": "not_run_out_of_scope",
            "R_reference_consensus": reference_label,
            "R_mechanism": "not_run_out_of_scope",
        }
        penalties: list[tuple[str, float]] = []
        if direction_conflicts.get(reaction_id):
            penalties.append((f"PDIRECTION:{reaction_id}", 0.05))
        penalty = min(0.30, sum(value for _, value in penalties))
        scored, coverage, observed, effective, final = _score_record(
            "reaction", REACTION_GROUPS, labels, rules, weights, penalty
        )
        fail_reasons = []
        if mass != "balanced" or charge != "balanced":
            fail_reasons.append("ordinary_mass_or_charge_gate_not_passed")
        if base["complex_status"].startswith("FAIL"):
            fail_reasons.append("complex_gate_incomplete")
        pending_reasons = [
            (
                "direction_conflict_pending_resolution"
                if direction_conflicts.get(reaction_id)
                else "direction_gate_not_evaluated"
            ),
            "compartment_gate_not_evaluated",
            "transport_gate_not_evaluated",
            "network_safety_gate_not_evaluated",
        ]
        hard_reasons = [*fail_reasons, *pending_reasons]
        hard_status = "fail" if fail_reasons else "pending"
        independent_groups = sum(
            scored[f"A_{group[2:].lower()}"] == "1" and float(scored[group] or 0) >= 0.50
            for group in REACTION_GROUPS
        )
        recommendation = (
            "suggest_supported_manual_review"
            if final >= 0.65 and coverage >= 0.65 and independent_groups >= 2 and hard_status == "pass"
            else "candidate_only"
        )
        rows.append({
            "reaction_evidence_id": f"REV{index:06d}", "reaction_id": reaction_id,
            "reaction_name": base["name"], "priority": base["priority"],
            "target_modules": base["target_modules"],
            "v01_simulation_status": base["simulation_status"],
            "modeling_construct": "false", "reaction_score_status": "applicable",
            **scored, "C_reaction": _fmt(coverage),
            "S_reaction_observed": _fmt(observed),
            "S_reaction_effective": _fmt(effective),
            "P_reaction_conflict": _fmt(penalty),
            "penalty_evidence_ids": ";".join(identifier for identifier, _ in penalties),
            "atomic_evidence_ids": "",
            "S_reaction_final": _fmt(final),
            "independent_support_groups": str(independent_groups),
            "direct_species_override": "false", "hard_gate_status": hard_status,
            "hard_gate_reasons": ";".join(hard_reasons),
            "reaction_support_recommendation": recommendation,
            "review_status": "scored_requires_manual_decision",
        })
    return rows


def build_modeling_gates(
    root: Path, baseline: Sequence[Mapping[str, str]]
) -> list[dict[str, str]]:
    media_rows = [
        row for row in read_tsv(root / "config/hx308_stage1_media_exchange_mapping.tsv")
        if row["mapping_status"] == "ready"
    ]
    exchange_conditions: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in media_rows:
        exchange_conditions[row["exchange_reaction_id"]].append(row)
    rows = []
    for base in baseline:
        if not _bool(base["modeling_construct"]):
            continue
        identifier = base["reaction_id"]
        lower = identifier.lower()
        if "biomass" in lower and not lower.startswith("dm"):
            role = "biomass_assembly"
            gate = (
                "pass_provisional_topology_only"
                if base["task_ids"] else "fail_unscoped_biomass"
            )
        elif lower.startswith(("ex_", "ex", "uicy_ex_")) or "exchange" in base["name"].lower():
            documented = exchange_conditions.get(identifier, [])
            role = "measured_or_documented_exchange" if documented else "unclassified_modeling_construct"
            gate = "pass_condition_controlled" if documented else "fail_undocumented_exchange"
        elif lower.startswith("dm"):
            role = "task_demand"
            gate = "pass_task_scoped" if base["task_ids"] else "fail_unscoped_demand"
        elif lower.startswith(("sink", "sk_")) or "sink" in base["name"].lower():
            role, gate = "temporary_sink", "fail_no_explicit_approval_or_expiry"
        else:
            role, gate = "unclassified_modeling_construct", "fail_unclassified"
        rows.append({
            "reaction_id": identifier, "modeling_role": role,
            "source": (
                "config/hx308_stage1_media_exchange_mapping.tsv"
                if exchange_conditions.get(identifier) else "reports/hx308-v02-baseline/v01_reaction_baseline.tsv"
            ),
            "condition_or_task": (
                ";".join(sorted({row["medium_id"] for row in exchange_conditions.get(identifier, [])}))
                or base["task_ids"]
            ),
            "allowed_bounds": (
                ";".join(sorted({f"{row['medium_id']}={row['lower_bound']},{row['upper_bound']}" for row in exchange_conditions.get(identifier, [])}))
                or f"{base['lower_bound']},{base['upper_bound']}"
            ),
            "expiry_or_removal_rule": (
                "condition_specific_bounds_only" if role == "measured_or_documented_exchange"
                else "task_copy_only" if role == "task_demand"
                else "replace_when_measured_biomass_available" if role == "biomass_assembly"
                else "closed_until_explicit_approval"
            ),
            "gate_status": gate,
            "simulation_action": "retain_with_gate" if gate.startswith("pass") else "close_or_exclude",
            "reviewer": "v02_evidence_policy", "review_date": FREEZE_DATE,
            "rationale": "Modeling constructs are not scored as in-vivo reactions.",
        })
    return rows


def build_atomic_evidence(
    root: Path,
    baseline: Sequence[Mapping[str, str]],
    gene_rows: Sequence[Mapping[str, str]],
    reaction_rows: Sequence[Mapping[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Create source-record-level evidence and link every aggregate/penalty to it."""

    source_specs = (
        ("SRC001", "E_evolution;E_function;E_mechanism;E_context;gene_model_conflict", "reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv", "reviewed_homology_leaf_audit", "OrthoFinder-3.1.5+reviewed-homology/RBH", "completed", "project_internal_derived", "repository governance and upstream fields"),
        ("SRC002", "E_evolution;paralog_conflict", "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv", "template_model_orthology", "multimodel-candidate-freeze-v0.1", "completed", "project_internal_derived", "repository governance and upstream fields"),
        ("SRC003", "E_function", "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv", "ko_eggnog_annotation", "KOfamScan-1.3.0+eggNOG-mapper-2.1.15", "completed", "mixed_upstream_terms", "KOfam/KEGG access terms; eggNOG CC-BY-4.0"),
        ("SRC004", "E_function", "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv", "swissprot_reviewed_homology", "UniProtKB-Swiss-Prot-freeze-2026-07", "completed", "CC-BY-4.0", "https://www.uniprot.org/help/license"),
        ("SRC005", "E_mechanism", "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv", "interpro_domain_annotation", "InterProScan-5.78-109.0", "completed", "EMBL-EBI_terms_of_use", "https://www.ebi.ac.uk/about/terms-of-use"),
        ("SRC006", "E_context", "reports/hx308-v02-localization/localization_consensus.tsv", "localization_topology_prediction", "DeepLoc-2.1+TargetP-2.0+SignalP-6.0i-Fast+WoLF-PSORT-0.2+TMbed-1.0.2", "completed", "mixed_tool_terms_derived_calls", "tool versions, local authorization and the slow_sequential gap are frozen in hx308-v02-localization"),
        ("SRC007", "E_structure", "config/hx308_v02_evidence_label_scores.tsv", "structure_availability_policy", "not-run-out-of-scope-policy", "not_run_out_of_scope", "project_internal_policy", "repository governance"),
        ("SRC008", "R_reference_consensus;direction_conflict", "reports/hx308-v02-blueprint-crosswalk/reaction_crosswalk.tsv", "qualified_reference_models", "v0.2-qualified-reference-crosswalk", "completed", "mixed_reference_model_licenses", "reports/hx308-v02-reference-models/reference_model_registry.tsv"),
        ("SRC011", "R_species", "config/hx308_v02_evidence_label_scores.tsv", "species_evidence_availability_policy", "no-reaction-resolved-HX308-source-in-this-pass", "not_run_out_of_scope", "project_internal_policy", "repository governance"),
        ("SRC012", "E_mechanism;gene_model_conflict", "reports/hx308-lipid-gene-model-audit/audit_classification.tsv", "gene_model_audit", "frozen-lipid-gene-model-audit", "completed", "project_internal_derived", "repository governance and source fields"),
        ("SRC013", "R_mechanism", "config/hx308_v02_evidence_label_scores.tsv", "mechanism_availability_policy", "mechanism-not-run-policy", "not_run_out_of_scope", "project_internal_policy", "repository governance"),
        ("SRC014", "R_phylogeny", "config/hx308_v02_evidence_label_scores.tsv", "phylogeny_availability_policy", "independent-phylogeny-not-run-policy", "not_run_out_of_scope", "project_internal_policy", "repository governance"),
        ("SRC015", "R_pathway_context", "config/hx308_v02_evidence_label_scores.tsv", "pathway_context_availability_policy", "independent-pathway-context-not-run-policy", "not_run_out_of_scope", "project_internal_policy", "repository governance"),
    )
    independence = {
        "E_evolution": "IG_EVO", "E_structure": "IG_STR",
        "E_function": "IG_FUN", "E_mechanism": "IG_MEC",
        "E_context": "IG_CTX", "R_species": "IG_RSP",
        "R_phylogeny": "IG_RPH", "R_pathway_context": "IG_RPA",
        "R_reference_consensus": "IG_RREF", "direction_conflict": "IG_DIR",
        "gene_model_conflict": "IG_GMODEL", "paralog_conflict": "IG_PARALOG",
        "R_mechanism": "IG_RMEC",
    }
    source_rows = []
    for source_id, groups, relative, source_family, version, run_status, license_value, license_evidence in source_specs:
        source_rows.append({
            "source_id": source_id, "group_ids": groups,
            "source_family": source_family, "source_version": version,
            "source_path": relative, "source_sha256": sha256(root / relative),
            "source_run_status": run_status, "access_date": FREEZE_DATE,
            "independence_groups": ";".join(independence[group] for group in groups.split(";")),
            "license_or_access": license_value, "license_evidence": license_evidence,
            "notes": "Each ledger row below identifies the exact contributing source record; correlated records remain one score group.",
        })

    atomic: list[dict[str, str]] = []
    links: dict[tuple[str, str, str], list[str]] = defaultdict(list)

    def add_atom(
        *, entity_type: str, query_id: str, target_id: str, reaction_id: str,
        gene_id: str, group_id: str, source_id: str, row_number: int | None = None,
        source_locator: str = "",
        observation_status: str = "support", availability: str = "1",
        identity: str = "", query_coverage: str = "", target_coverage: str = "",
        e_value: str = "", bitscore: str = "", tm_score: str = "",
        evidence_label: str = "", expected_target: str = "",
        comparison_rule: str = "", parent_atomic_evidence_ids: str = "",
    ) -> str:
        atom_id = f"AEV{len(atomic) + 1:07d}"
        atomic.append({
            "atomic_evidence_id": atom_id, "entity_type": entity_type,
            "query_id": query_id, "target_id": target_id,
            "reaction_id": reaction_id, "gene_id": gene_id,
            "group_id": group_id, "source_id": source_id,
            "source_record_locator": source_locator or f"row={row_number}",
            "observation_status": observation_status,
            "availability": availability,
            "identity": identity, "query_coverage": query_coverage,
            "target_coverage": target_coverage, "e_value": e_value,
            "bitscore": bitscore, "tm_score": tm_score,
            "evidence_label": evidence_label, "expected_target": expected_target,
            "comparison_rule": comparison_rule,
            "parent_atomic_evidence_ids": parent_atomic_evidence_ids,
        })
        return atom_id

    candidate_genes = {row["gene_id"] for row in gene_rows}
    leaf_path = root / "reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv"
    for row_number, row in enumerate(read_tsv(leaf_path), 2):
        gene_id = row["hx_gene_id"]
        if not gene_id or gene_id not in candidate_genes:
            continue
        atom = add_atom(
            entity_type="gene_reaction", query_id=gene_id,
            target_id=row["template_leaf_id"], reaction_id=row["reaction_id"],
            gene_id=gene_id, group_id="E_evolution", source_id="SRC001",
            row_number=row_number, evidence_label=(
                f"rbh={row['rbh_convergence']};independent={row['independent_evidence_count']}"
            ),
        )
        links[("pair", f"{row['reaction_id']}\t{gene_id}", "E_evolution")].append(atom)
        if row["ko_ids"] or row["eggnog_class"] or row["swissprot_function_match"].startswith("true"):
            function_atom = add_atom(
                entity_type="gene_reaction", query_id=gene_id,
                target_id=row["ko_ids"] or row["template_leaf_id"],
                reaction_id=row["reaction_id"], gene_id=gene_id,
                group_id="E_function", source_id="SRC001", row_number=row_number,
                evidence_label="reaction_specific_function_audit",
                expected_target=row["ko_ids"] or row["template_leaf_id"],
                comparison_rule="leaf_ko_eggnog_swissprot_concordance",
            )
            links[("pair", f"{row['reaction_id']}\t{gene_id}", "E_function")].append(function_atom)
        if row["interpro_function_match"]:
            mechanism_observation = (
                "support" if row["interpro_function_match"].startswith("true")
                else "no_support"
            )
            mechanism_atom = add_atom(
                entity_type="gene_reaction", query_id=gene_id,
                target_id=row["template_leaf_id"], reaction_id=row["reaction_id"],
                gene_id=gene_id, group_id="E_mechanism", source_id="SRC001",
                row_number=row_number, observation_status=mechanism_observation,
                evidence_label="reaction_specific_interpro_comparison",
                expected_target=row["template_leaf_id"],
                comparison_rule="leaf_interpro_function_match",
            )
            links[("pair", f"{row['reaction_id']}\t{gene_id}", "E_mechanism")].append(mechanism_atom)
        if row["localization_gate"] or row["hard_exclusion"]:
            context_direction = "conflict" if row["hard_exclusion"] else "support"
            context_atom = add_atom(
                entity_type="gene_reaction", query_id=gene_id,
                target_id=row["localization_gate"], reaction_id=row["reaction_id"],
                gene_id=gene_id, group_id="E_context", source_id="SRC001",
                row_number=row_number, observation_status=context_direction,
                evidence_label="reaction_specific_localization_gate",
                expected_target=row["localization_gate"],
                comparison_rule="leaf_localization_and_hard_exclusion",
            )
            links[("pair", f"{row['reaction_id']}\t{gene_id}", "E_context")].append(context_atom)
        if row["gene_model_risk"]:
            conflict_atom = add_atom(
                entity_type="gene_reaction", query_id=gene_id,
                target_id=row["template_leaf_id"], reaction_id=row["reaction_id"],
                gene_id=gene_id, group_id="gene_model_conflict",
                source_id="SRC001", row_number=row_number,
                observation_status="conflict", availability="1",
                evidence_label=row["gene_model_risk"],
                expected_target="complete_reaction_specific_gene_model",
                comparison_rule="leaf_gene_model_risk",
            )
            links[("pair", f"{row['reaction_id']}\t{gene_id}", "gene_model_conflict")].append(conflict_atom)

    candidate_path = root / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv"
    candidate_source_rows = read_tsv(candidate_path)
    resolved, _ = _resolve_candidate_rows(baseline, candidate_source_rows)
    resolved_lookup = {row_number: reaction_id for _, reaction_id, row_number in resolved}
    for row_number, row in enumerate(candidate_source_rows, 2):
        gene_id = row["hx_gene_id"]
        if not gene_id:
            continue
        reaction_id = resolved_lookup.get(row_number, "")
        atom = add_atom(
            entity_type="gene_reaction" if reaction_id else "cluster_gene",
            query_id=gene_id, target_id=row["template_leaf_id"],
            reaction_id=reaction_id, gene_id=gene_id, group_id="E_evolution",
            source_id="SRC002", row_number=row_number,
            identity=row["orthology_pident"], query_coverage=row["orthology_hx_coverage"],
            target_coverage=row["orthology_aurli1_coverage"],
            bitscore=row["orthology_bitscore"],
            evidence_label="template_orthology_candidate",
            expected_target=row["template_leaf_id"],
            comparison_rule="unique_template_provenance_and_orthology_quality",
        )
        if reaction_id:
            links[("pair", f"{reaction_id}\t{gene_id}", "E_evolution")].append(atom)
            if row["orthology_quality_tier"] in {
                "partial_or_low_identity", "partial_fragment", "low_coverage"
            }:
                conflict_atom = add_atom(
                    entity_type="gene_reaction", query_id=gene_id,
                    target_id=row["template_leaf_id"], reaction_id=reaction_id,
                    gene_id=gene_id, group_id="paralog_conflict",
                    source_id="SRC002", row_number=row_number,
                    observation_status="conflict", availability="1",
                    identity=row["orthology_pident"],
                    query_coverage=row["orthology_hx_coverage"],
                    target_coverage=row["orthology_aurli1_coverage"],
                    bitscore=row["orthology_bitscore"],
                    evidence_label=row["orthology_quality_tier"],
                    expected_target="reaction_specific_full_length_ortholog",
                    comparison_rule="partial_orthology_paralog_penalty",
                    parent_atomic_evidence_ids=atom,
                )
                links[("pair", f"{reaction_id}\t{gene_id}", "paralog_conflict")].append(conflict_atom)

    for source_id, relative, group_id, target_field, label_field in (
        ("SRC003", "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv", "E_function", "ko_id", "evidence_status"),
        ("SRC004", "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv", "E_function", "swissprot_accession", "evidence_class"),
        ("SRC005", "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv", "E_mechanism", "interpro_accessions", "interpro_catalytic_candidate"),
        ("SRC006", "reports/hx308-v02-localization/localization_consensus.tsv", "E_context", "provisional_compartment", "compartment_consensus_status"),
    ):
        for row_number, row in enumerate(read_tsv(root / relative), 2):
            gene_id = row["gene_id"]
            if gene_id not in candidate_genes:
                continue
            target = row.get(target_field, "")
            if source_id == "SRC005" and not target:
                target = row.get("signature_accessions", "")
            label = row.get(label_field, "")
            observation = "support" if target else "no_hit"
            direction = "support" if target else "no_hit"
            if source_id == "SRC005" and label != "true":
                observation = direction = "no_support"
            if source_id == "SRC006" and int(row.get("conflict_count", "0") or 0):
                observation = direction = "conflict"
            atom = add_atom(
                entity_type="gene", query_id=gene_id, target_id=target,
                reaction_id="", gene_id=gene_id, group_id=group_id,
                source_id=source_id, row_number=row_number,
                observation_status=observation,
                availability="0" if observation == "no_hit" else "1",
                identity=row.get("pident", ""),
                query_coverage=row.get("query_coverage_pct", ""),
                target_coverage=row.get("reference_coverage_pct", ""),
                e_value=row.get("evalue", row.get("e_value", "")),
                bitscore=row.get("bitscore", row.get("kofam_score", "")),
                evidence_label=label,
            )
            links[("gene", gene_id, group_id)].append(atom)

    for row_number, row in enumerate(read_tsv(root / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv"), 2):
        gene_id = row["gene_id"]
        if gene_id not in candidate_genes:
            continue
        direction = "conflict" if row["classification"] in {"likely_truncated_gene_model", "likely_false_fusion"} else "support"
        atom = add_atom(
            entity_type="gene", query_id=gene_id, target_id=row["candidate_id"],
            reaction_id="", gene_id=gene_id, group_id="gene_model_conflict",
            source_id="SRC012", row_number=row_number,
            observation_status=direction,
            evidence_label=row["classification"],
        )
        links[("gene", gene_id, "gene_model_conflict")].append(atom)

    for row_number, row in enumerate(read_tsv(root / "reports/hx308-v02-blueprint-crosswalk/reaction_crosswalk.tsv"), 2):
        reaction_id = row["hx308_reaction_id"]
        if not reaction_id:
            continue
        if row["mapping_status"] == "exact_stoichiometry":
            atom = add_atom(
                entity_type="reaction", query_id=row["reference_reaction_id"],
                target_id=reaction_id, reaction_id=reaction_id, gene_id="",
                group_id="R_reference_consensus", source_id="SRC008",
                row_number=row_number,
                evidence_label="exact_stoichiometry",
                expected_target=reaction_id,
                comparison_rule="qualified_reference_exact_stoichiometry",
            )
            links[("reaction", reaction_id, "R_reference_consensus")].append(atom)
        if row["direction_status"] not in {"consistent", "not_applicable"}:
            atom = add_atom(
                entity_type="reaction", query_id=row["reference_reaction_id"],
                target_id=reaction_id, reaction_id=reaction_id, gene_id="",
                group_id="direction_conflict", source_id="SRC008",
                row_number=row_number, observation_status="conflict",
                evidence_label=row["direction_status"],
                expected_target="resolved_reaction_direction",
                comparison_rule="reference_direction_consistency",
            )
            links[("reaction", reaction_id, "direction_conflict")].append(atom)

    rule_path = root / "config/hx308_v02_evidence_label_scores.tsv"
    rule_rows = list(enumerate(read_tsv(rule_path), 2))
    unavailable_rule_rows = {
        row["group_id"]: row_number
        for row_number, row in rule_rows
        if row["source_run_status"] == "not_run_out_of_scope"
    }
    policy_atoms = {}
    for group_id, source_id in (
        ("E_structure", "SRC007"), ("R_species", "SRC011"),
        ("R_mechanism", "SRC013"), ("R_phylogeny", "SRC014"),
        ("R_pathway_context", "SRC015"),
    ):
        policy_atoms[group_id] = add_atom(
            entity_type="availability_policy", query_id="", target_id="",
            reaction_id="", gene_id="", group_id=group_id, source_id=source_id,
            row_number=unavailable_rule_rows[group_id],
            observation_status="not_applicable", availability="0",
            evidence_label="not_run_out_of_scope",
        )

    baseline_by_id = {row["reaction_id"]: row for row in baseline}

    def atom_record(atom_id: str) -> dict[str, str]:
        return atomic[int(atom_id.removeprefix("AEV")) - 1]

    for row in gene_rows:
        pair_key = f"{row['reaction_id']}\t{row['gene_id']}"
        by_group = {
            "E_evolution": links.get(("pair", pair_key, "E_evolution"), []),
            "E_structure": [policy_atoms["E_structure"]],
            "E_function": [
                *links.get(("pair", pair_key, "E_function"), []),
                *links.get(("gene", row["gene_id"], "E_function"), []),
            ],
            "E_mechanism": [
                *links.get(("pair", pair_key, "E_mechanism"), []),
                *links.get(("gene", row["gene_id"], "E_mechanism"), []),
                *links.get(("gene", row["gene_id"], "gene_model_conflict"), []),
            ],
            "E_context": [
                *links.get(("pair", pair_key, "E_context"), []),
                *links.get(("gene", row["gene_id"], "E_context"), []),
            ],
        }
        representative_sources = {
            "E_evolution": "SRC001", "E_function": "SRC003",
            "E_mechanism": "SRC005", "E_context": "SRC006",
        }
        for group_id, source_id in representative_sources.items():
            observation = row[f"{group_id}_observation_status"]
            reaction_specific = any(
                atom_record(atom_id)["reaction_id"] == row["reaction_id"]
                and atom_record(atom_id)["group_id"] == group_id
                and atom_record(atom_id)["observation_status"] == observation
                for atom_id in by_group[group_id]
            )
            if reaction_specific:
                continue
            audit_atom = add_atom(
                entity_type="reaction_specific_adjudication",
                query_id=row["gene_id"], target_id=row["reaction_id"],
                reaction_id=row["reaction_id"], gene_id=row["gene_id"],
                group_id=group_id, source_id=source_id,
                source_locator=(
                    f"query={row['gene_id']};reaction={row['reaction_id']};"
                    f"result={observation}"
                ),
                observation_status=observation,
                availability=row[f"A_{group_id[2:].lower()}"],
                evidence_label=f"reaction_specific_result={observation}",
                expected_target=(
                    baseline_by_id[row["reaction_id"]]["compartments"]
                    if group_id == "E_context"
                    else row["template_leaf_ids"] or row["reaction_id"]
                ),
                comparison_rule=row[f"{group_id}_rule_id"],
                parent_atomic_evidence_ids=";".join(by_group[group_id]),
            )
            by_group[group_id].append(audit_atom)
        penalty_ids: list[str] = []
        for penalty in row["penalty_evidence_ids"].split(";") if row["penalty_evidence_ids"] else []:
            if penalty.startswith("PGENE_MODEL:"):
                pair_conflicts = [
                    atom_id
                    for atom_id in links.get(("pair", pair_key, "gene_model_conflict"), [])
                    if atom_record(atom_id)["observation_status"] == "conflict"
                ]
                penalty_ids.extend(pair_conflicts)
                global_conflicts = [
                    atom_id
                    for atom_id in links.get(("gene", row["gene_id"], "gene_model_conflict"), [])
                    if atom_record(atom_id)["observation_status"] == "conflict"
                ]
                if not pair_conflicts and global_conflicts:
                    penalty_ids.append(add_atom(
                        entity_type="reaction_specific_adjudication",
                        query_id=row["gene_id"], target_id=row["reaction_id"],
                        reaction_id=row["reaction_id"], gene_id=row["gene_id"],
                        group_id="gene_model_conflict", source_id="SRC012",
                        source_locator=(
                            f"query={row['gene_id']};reaction={row['reaction_id']};"
                            "result=conflict"
                        ),
                        observation_status="conflict", availability="1",
                        evidence_label="reaction_specific_gene_model_conflict",
                        expected_target="complete_reaction_specific_gene_model",
                        comparison_rule="global_gene_model_conflict_applies_to_reaction_candidate",
                        parent_atomic_evidence_ids=";".join(global_conflicts),
                    ))
            elif penalty.startswith("PLOCALIZATION:"):
                pair_conflicts = [
                    atom_id
                    for atom_id in by_group["E_context"]
                    if atom_record(atom_id)["reaction_id"] == row["reaction_id"]
                    and atom_record(atom_id)["gene_id"] == row["gene_id"]
                    and atom_record(atom_id)["observation_status"] == "conflict"
                ]
                penalty_ids.extend(pair_conflicts)
                global_conflicts = [
                    atom_id
                    for atom_id in links.get(("gene", row["gene_id"], "E_context"), [])
                    if atom_record(atom_id)["observation_status"] == "conflict"
                ]
                if not pair_conflicts and global_conflicts:
                    penalty_ids.append(add_atom(
                        entity_type="reaction_specific_adjudication",
                        query_id=row["gene_id"], target_id=row["reaction_id"],
                        reaction_id=row["reaction_id"], gene_id=row["gene_id"],
                        group_id="E_context", source_id="SRC006",
                        source_locator=(
                            f"query={row['gene_id']};reaction={row['reaction_id']};"
                            "result=conflict"
                        ),
                        observation_status="conflict", availability="1",
                        evidence_label="reaction_specific_localization_uncertainty",
                        expected_target=baseline_by_id[row["reaction_id"]]["compartments"],
                        comparison_rule="unresolved_predictor_conflict_blocks_compartment_assignment",
                        parent_atomic_evidence_ids=";".join(global_conflicts),
                    ))
            elif penalty.startswith("PPARALOG:"):
                penalty_ids.extend(links.get(("pair", pair_key, "paralog_conflict"), []))
        row["penalty_evidence_ids"] = ";".join(dict.fromkeys(penalty_ids))
        row["atomic_evidence_ids"] = ";".join(dict.fromkeys([
            *(atom for ids in by_group.values() for atom in ids),
            *penalty_ids,
        ]))

    for row in reaction_rows:
        reference_atoms = links.get(
            ("reaction", row["reaction_id"], "R_reference_consensus"), []
        )
        if (
            row["reaction_score_status"] == "applicable"
            and row["R_reference_consensus_observation_status"] == "no_hit"
        ):
            reference_atoms = [
                add_atom(
                    entity_type="source_query_audit", query_id=row["reaction_id"],
                    target_id="", reaction_id=row["reaction_id"], gene_id="",
                    group_id="R_reference_consensus", source_id="SRC008",
                    source_locator=(
                        f"query={row['reaction_id']};result=no_hit"
                    ),
                    observation_status="no_hit", availability="0",
                    evidence_label="source_scan_result=no_hit",
                    expected_target=row["reaction_id"],
                    comparison_rule=row["R_reference_consensus_rule_id"],
                )
            ]
        atoms = [
            policy_atoms["R_species"], policy_atoms["R_phylogeny"],
            policy_atoms["R_pathway_context"], policy_atoms["R_mechanism"],
            *reference_atoms,
            *links.get(("reaction", row["reaction_id"], "direction_conflict"), []),
        ] if row["reaction_score_status"] == "applicable" else []
        row["atomic_evidence_ids"] = ";".join(dict.fromkeys(atoms))
        if row["penalty_evidence_ids"]:
            row["penalty_evidence_ids"] = ";".join(
                links.get(("reaction", row["reaction_id"], "direction_conflict"), [])
            )
    return source_rows, atomic


def normalize_atomic_evidence(
    rows: Sequence[Mapping[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    """Normalize the atomic index from detailed source/adjudication records.

    The compact index is the foreign-key target for aggregate and penalty links.
    Detail tables preserve exact source locators, metrics, expected targets,
    comparison rules, and parent atoms.  Splitting is a lossless storage
    representation; file-size policy must never truncate evidence or reduce
    model precision.
    """

    adjudication_types = {
        "reaction_specific_adjudication", "source_query_audit",
    }
    index_rows: list[dict[str, str]] = []
    source_records: list[dict[str, str]] = []
    adjudications: list[dict[str, str]] = []
    detail_fields = (
        "atomic_evidence_id", "query_id", "target_id", "source_record_locator",
        "identity", "query_coverage", "target_coverage", "e_value", "bitscore",
        "tm_score", "evidence_label", "expected_target", "comparison_rule",
        "parent_atomic_evidence_ids",
    )
    for row in rows:
        detail_class = (
            "adjudication" if row["entity_type"] in adjudication_types
            else "source_record"
        )
        index_rows.append({
            "atomic_evidence_id": row["atomic_evidence_id"],
            "detail_class": detail_class,
            "entity_type": row["entity_type"],
            "reaction_id": row["reaction_id"], "gene_id": row["gene_id"],
            "group_id": row["group_id"], "source_id": row["source_id"],
            "observation_status": row["observation_status"],
            "availability": row["availability"],
        })
        detail = {field: row[field] for field in detail_fields}
        (adjudications if detail_class == "adjudication" else source_records).append(detail)
    return index_rows, source_records, adjudications


def build_secondary_outputs(
    root: Path,
    baseline: Sequence[Mapping[str, str]],
    gene_rows: Sequence[Mapping[str, str]],
    reaction_rows: Sequence[Mapping[str, str]],
    modeling_gates: Sequence[Mapping[str, str]],
) -> dict[str, tuple[Sequence[str], list[dict[str, str]]]]:
    baseline_by_id = {row["reaction_id"]: row for row in baseline}
    reaction_by_id = {row["reaction_id"]: row for row in reaction_rows}
    gene_by_reaction: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for row in gene_rows:
        gene_by_reaction[row["reaction_id"]].append(row)
    gate_by_id = {row["reaction_id"]: row for row in modeling_gates}

    correlation = [
        {"correlation_group": "COR001", "source_families": "KOfam;eggNOG;Swiss-Prot_name", "aggregation_rule": "collapse annotations propagated from one homology hit", "independent_vote_count": "1", "rationale": "Prevents repeated functional labels from becoming multiple votes."},
        {"correlation_group": "COR002", "source_families": "Foldseek;US-align", "aggregation_rule": "one query-target structure pair is one family", "independent_vote_count": "1", "rationale": "Structure aligners on the same pair are correlated."},
        {"correlation_group": "COR003", "source_families": "WoLF_PSort;DeepLoc;TargetP;SignalP", "aggregation_rule": "retain observations but use one context score group", "independent_vote_count": "1", "rationale": "Predictors are not independent biological experiments."},
        {"correlation_group": "COR004", "source_families": "reference_models_same_source_family", "aggregation_rule": "collapse descendants and standardized copies", "independent_vote_count": "1", "rationale": "Avoid model lineage pseudo-replication."},
    ]

    calibration_rows = [{
        "calibration_id": "CAL001",
        "threshold_policy": "gene_B_or_A+C>=0.65+two_groups+hard_gate_pass",
        "label_set": "not_available_independent_of_feature_generation",
        "positive_examples": "0", "negative_examples": "0", "holdout_examples": "0",
        "sensitivity": "", "specificity": "",
        "calibration_status": "not_performed_no_independent_labels",
        "rationale": (
            "Legacy accepted_for_leaf and current-model membership are downstream curation labels "
            "and are excluded from score features and performance estimation to prevent leakage."
        ),
    }]

    queue = [
        {
            "queue_id": f"QR{index:06d}", "entity_type": "gene_reaction",
            "reaction_id": row["reaction_id"], "gene_id": row["gene_id"],
            "priority": row["priority"], "gene_grade": row["gene_grade"],
            "score": row["S_gene_final"], "coverage": row["C_gene"],
            "hard_gate_status": row["hard_gate_status"],
            "review_reason": "P0/P1 or grade B/A candidate requires manual decision",
            "review_status": "pending_manual_review",
        }
        for index, row in enumerate(
            [row for row in gene_rows if row["priority"] in {"P0", "P1"} or row["gene_grade"] in {"A", "B"}], 1
        )
    ]
    decision_ledger = [
        {
            "decision_id": f"SDEC{index:06d}", "entity_type": "gene_reaction",
            "reaction_id": row["reaction_id"], "gene_id": row["gene_id"],
            "score": row["S_gene_final"], "coverage": row["C_gene"],
            "grade": row["gene_grade"], "recommendation": row["gene_support_recommendation"],
            "manual_decision": "pending", "reviewer": "", "review_date": "",
            "rationale": "Score ranks evidence but does not activate reactions.",
        }
        for index, row in enumerate(gene_rows, 1)
    ]

    orphan_rows = []
    for index, base in enumerate(baseline, 1):
        if _bool(base["modeling_construct"]) or base["gene_ids"]:
            continue
        reaction = reaction_by_id[base["reaction_id"]]
        orphan_rows.append({
            "orphan_id": f"ORPH{len(orphan_rows) + 1:05d}",
            "reaction_id": base["reaction_id"], "reaction_name": base["name"],
            "priority": base["priority"], "target_modules": base["target_modules"],
            "reaction_score": reaction["S_reaction_final"],
            "reaction_coverage": reaction["C_reaction"],
            "v01_simulation_status": base["simulation_status"],
            "orphan_activation_eligible": "false",
            "reason": "No reviewed gene branch; reaction remains candidate pending strict orphan rule.",
            "next_action": "deep_gene_mining_or_direct_species_evidence",
        })

    mining_rows = []
    for row in gene_rows:
        if row["priority"] not in {"P0", "P1"} or row["gene_support_recommendation"] != "candidate_only":
            continue
        mining_rows.append({
            "candidate_id": f"MINE{len(mining_rows) + 1:06d}",
            "reaction_id": row["reaction_id"], "gene_id": row["gene_id"],
            "priority": row["priority"], "target_modules": row["target_modules"],
            "orthology_hog_status": row["E_evolution_source_run_status"],
            "reviewed_homolog_status": row["E_function_source_run_status"],
            "curated_hmm_status": "not_run_out_of_scope",
            "interpro_pfam_status": row["E_mechanism_source_run_status"],
            "structure_search_status": row["E_structure_source_run_status"],
            "length_motif_status": "completed_from_swissprot_interpro",
            "localization_status": row["E_context_source_run_status"],
            "tblastn_status": "not_run_out_of_scope",
            "miniprot_exonerate_status": "targeted_only_not_global",
            "gene_model_audit_status": "targeted_only_not_global",
            "omics_support_status": "not_available",
            "score": row["S_gene_final"], "coverage": row["C_gene"],
            "adjudication_status": "blocked_pending_missing_search_families",
            "next_action": "curated_HMM+structure+genome_alignment_if_reaction_selected",
        })

    repair_source = read_tsv(root / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    repair_rows = [
        {
            "repair_id": f"GREPAIR{index:03d}", "gene_id": row["gene_id"],
            "role": row["role"], "classification": row["classification"],
            "candidate_id": row["candidate_id"], "current_length_aa": row["current_length_aa"],
            "candidate_length_aa": row["candidate_length_aa"],
            "evidence": f"{row['primary_alignment']}; {row['gene_model_evidence']}; {row['domain_evidence']}",
            "gpr_action": row["gpr_action"], "validation_status": "requires_transcript_or_read_validation" if row["classification"] != "confirmed_complete" else "no_repair_required",
            "limitation": row["limitation"],
        }
        for index, row in enumerate(repair_source, 1)
    ]

    priority_genes = sorted({row["gene_id"] for row in gene_rows if row["priority"] in {"P0", "P1"}})
    structure_rows = [
        {
            "structure_evidence_id": f"STR{index:05d}", "gene_id": gene_id,
            "query_structure_source": "not_available", "target_structure": "",
            "foldseek_source_run_status": "not_run_out_of_scope",
            "usalign_source_run_status": "not_run_out_of_scope",
            "observation_status": "not_applicable", "tm_score": "",
            "query_coverage": "", "catalytic_site_status": "not_evaluated",
            "available_for_scoring": "false",
            "decision": "missing_evidence_not_negative_support",
        }
        for index, gene_id in enumerate(priority_genes, 1)
    ]

    proposals = []
    for reaction_id in sorted(gene_by_reaction):
        candidates = gene_by_reaction[reaction_id]
        supported = sorted({row["gene_id"] for row in candidates if row["gene_support_recommendation"] == "suggest_supported_manual_review"})
        current = baseline_by_id[reaction_id]["gpr"]
        proposals.append({
            "proposal_id": f"GPRP{len(proposals) + 1:05d}", "reaction_id": reaction_id,
            "current_gpr": current, "proposed_gpr": current if current else "",
            "logic_type": (
                "carry_forward_exact_current_ast" if current
                else "candidate_inventory_no_boolean_proposal"
            ),
            "supported_gene_ids": ";".join(supported),
            "proposal_status": "carry_forward_current_unchanged" if current else "pending_manual_review",
            "complex_gate_status": baseline_by_id[reaction_id]["complex_status"],
            "rationale": "Current GPR is copied byte-for-byte when present; score-ranked candidates never invent replacement AND/OR logic.",
        })

    complex_source = read_tsv(root / "reports/hx308-gpr/transport-complex-completion/incomplete_complex_queue.tsv")
    complex_rows = [dict(row, v02_completion_status="incomplete_blocked", simulation_gate="blocked") for row in complex_source]
    localization = read_tsv(root / "reports/hx308-v02-localization/localization_consensus.tsv")
    compartment_rows = [
        {
            "gene_id": row["gene_id"], "provisional_compartment": row["provisional_compartment"],
            "compartment_consensus_status": row["compartment_consensus_status"],
            "topology_consensus_status": row["topology_consensus_status"],
            "deeploc_selected_mode": row["deeploc_selected_mode"],
            "deeploc_prediction_label": row["deeploc_prediction_label"],
            "targetp_prediction_label": row["targetp_prediction_label"],
            "signalp_prediction_label": row["signalp_prediction_label"],
            "conflict_count": row["conflict_count"],
            "authorization_gaps": row["authorization_gaps"],
            "forced_review_gaps": row["forced_review_gaps"],
            "assignment_status": "provisional_not_activation_sufficient",
            "activation_gate": "requires_manual_resolution_or_orthogonal_strong_evidence",
        }
        for row in localization
    ]
    transport_source = read_tsv(root / "reports/hx308-gpr/transport-complex-completion/transport_candidate_triage.tsv")
    transport_rows = [dict(row, v02_completion_status="candidate_queue_only", simulation_gate="no_automatic_activation") for row in transport_source]

    statuses = []
    accepted_rows = []
    blocked_rows = []
    rejected_rows: list[dict[str, str]] = []
    gene_not_applicable_pattern = re.compile(
        r"spontaneous|non.?enzym|passive diffusion|free diffusion", re.IGNORECASE
    )
    for index, base in enumerate(baseline, 1):
        reaction = reaction_by_id[base["reaction_id"]]
        genes = gene_by_reaction.get(base["reaction_id"], [])
        modeling = _bool(base["modeling_construct"])
        if modeling:
            gate = gate_by_id[base["reaction_id"]]
            evidence_status = "Candidate"
            gene_status, gpr_gate = "not_applicable", "not_applicable"
            legacy_gpr_audit = "not_applicable_modeling_construct"
            hard_status = gate["gate_status"]
            hard_vector = f"modeling_role={gate['modeling_role']};gate={gate['gate_status']}"
            gate_passed = gate["gate_status"].startswith("pass")
            provisional_simulation = base["simulation_status"] if gate_passed else "inactive_retained"
            provisional_bounds = (
                f"{base['lower_bound']},{base['upper_bound']}" if gate_passed else "0,0"
            )
        else:
            evidence_status = (
                "Supported" if reaction["reaction_support_recommendation"] == "suggest_supported_manual_review"
                else "Orphan-biological" if not base["gene_ids"] and float(reaction["S_reaction_final"] or 0) >= 0.75
                else "Candidate"
            )
            gene_not_applicable = bool(gene_not_applicable_pattern.search(base["name"]))
            gene_status = "not_applicable" if gene_not_applicable else "applicable"
            legacy_gpr_audit = (
                "present_requires_removal_review" if gene_not_applicable and base["gpr"]
                else "none_expected" if gene_not_applicable
                else "not_applicable_enzyme_reaction"
            )
            gpr_gate = "not_applicable" if gene_not_applicable else (
                "pass" if any(row["gene_support_recommendation"] == "suggest_supported_manual_review" for row in genes)
                else "incomplete"
            )
            hard_status = reaction["hard_gate_status"]
            hard_vector = (
                f"identity=baseline_canonical;mass={base['mass_balance_status']};"
                f"charge={base['charge_balance_status']};complex={base['complex_status']};"
                f"reaction_score_gate={reaction['hard_gate_status']}"
            )
            provisional_simulation = (
                "active"
                if evidence_status in {"Verified", "Supported", "Orphan-biological"}
                and base["simulation_status"] == "active" and hard_status == "pass"
                and gpr_gate in {"pass", "not_applicable"}
                else "inactive_retained"
            )
            provisional_bounds = (
                f"{base['lower_bound']},{base['upper_bound']}"
                if provisional_simulation == "active" else "0,0"
            )
        status_row = {
            "status_id": f"RSTAT{index:05d}", "reaction_id": base["reaction_id"],
            "evidence_status": evidence_status, "gene_score_status": gene_status,
            "gpr_gate_status": gpr_gate,
            "legacy_gpr_audit_status": legacy_gpr_audit,
            "simulation_status": provisional_simulation,
            "bounds_before": f"{base['lower_bound']},{base['upper_bound']}",
            "bounds_after_provisional": provisional_bounds,
            "reaction_score": reaction["S_reaction_final"],
            "reaction_coverage": reaction["C_reaction"],
            "hard_gate_status": hard_status, "hard_gate_vector": hard_vector,
            "reviewer": "v02_evidence_policy", "review_date": FREEZE_DATE,
            "decision_status": "provisional_pending_model_build",
            "rationale": "Axes are recorded independently; final bounds are decided by the canonical v0.2 registry build.",
        }
        statuses.append(status_row)
        if evidence_status in {"Verified", "Supported", "Orphan-biological"} and provisional_simulation == "active" and hard_status == "pass":
            accepted_rows.append(status_row)
        elif evidence_status == "Rejected":
            rejected_rows.append(status_row)
        else:
            blocked_rows.append(status_row)

    decisions = [
        {
            "curation_id": f"CUR{index:05d}", "reaction_id": row["reaction_id"],
            "decision": row["decision_status"], "evidence_status": row["evidence_status"],
            "simulation_status": row["simulation_status"], "hard_gate_status": row["hard_gate_status"],
            "reviewer": row["reviewer"], "review_date": row["review_date"],
            "rationale": row["rationale"],
        }
        for index, row in enumerate(statuses, 1)
    ]

    return {
        "evidence_source_correlation.tsv": (tuple(correlation[0]), correlation),
        "evidence_score_calibration.tsv": (tuple(calibration_rows[0]), calibration_rows),
        "candidate_review_queue.tsv": (tuple(queue[0]) if queue else ("queue_id",), queue),
        "score_decision_ledger.tsv": (tuple(decision_ledger[0]), decision_ledger),
        "orphan_reaction_registry.tsv": (tuple(orphan_rows[0]) if orphan_rows else ("orphan_id",), orphan_rows),
        "gene_mining_candidates.tsv": (tuple(mining_rows[0]) if mining_rows else ("candidate_id",), mining_rows),
        "gene_model_repair_candidates.tsv": (tuple(repair_rows[0]), repair_rows),
        "structure_hits.tsv": (tuple(structure_rows[0]) if structure_rows else ("structure_evidence_id",), structure_rows),
        "gpr_proposals.tsv": (tuple(proposals[0]) if proposals else ("proposal_id",), proposals),
        "complex_completion.tsv": (tuple(complex_rows[0]), complex_rows),
        "compartment_assignments.tsv": (tuple(compartment_rows[0]), compartment_rows),
        "transport_completion.tsv": (tuple(transport_rows[0]), transport_rows),
        "curation_decisions.tsv": (tuple(decisions[0]), decisions),
        "reaction_status_registry.tsv": (tuple(statuses[0]), statuses),
        "accepted_reactions.tsv": (tuple(statuses[0]), accepted_rows),
        "blocked_candidates.tsv": (tuple(statuses[0]), blocked_rows),
        "rejected_reactions.tsv": (tuple(statuses[0]), rejected_rows),
    }


def _schema(outputs: Mapping[str, tuple[Sequence[str], Sequence[Mapping[str, str]]]]) -> dict[str, object]:
    primary = {
        "gene_reaction_evidence_matrix.tsv": ["evidence_id"],
        "reaction_existence_evidence.tsv": ["reaction_evidence_id"],
        "modeling_construct_gate.tsv": ["reaction_id"],
        "candidate_review_queue.tsv": ["queue_id"],
        "score_decision_ledger.tsv": ["decision_id"],
        "orphan_reaction_registry.tsv": ["orphan_id"],
        "gene_mining_candidates.tsv": ["candidate_id"],
        "gene_model_repair_candidates.tsv": ["repair_id"],
        "structure_hits.tsv": ["structure_evidence_id"],
        "gpr_proposals.tsv": ["proposal_id"],
        "compartment_assignments.tsv": ["gene_id"],
        "transport_completion.tsv": ["gene_id"],
        "complex_completion.tsv": ["reaction_cluster_id", "template_model", "template_reaction_id"],
        "curation_decisions.tsv": ["curation_id"],
        "reaction_status_registry.tsv": ["reaction_id"],
        "accepted_reactions.tsv": ["reaction_id"],
        "blocked_candidates.tsv": ["reaction_id"],
        "rejected_reactions.tsv": ["reaction_id"],
        "evidence_source_correlation.tsv": ["correlation_group"],
        "evidence_score_calibration.tsv": ["calibration_id"],
        "evidence_scoring_policy.tsv": ["score_domain", "group_id"],
        "reaction_evidence_scoring_policy.tsv": ["score_domain", "group_id"],
        "evidence_label_scores.tsv": ["rule_id"],
        "evidence_source_registry.tsv": ["source_id"],
        "atomic_evidence_ledger.tsv": ["atomic_evidence_id"],
        "atomic_evidence_source_records.tsv": ["atomic_evidence_id"],
        "atomic_evidence_adjudications.tsv": ["atomic_evidence_id"],
        "unresolved_cluster_gene_evidence.tsv": ["cluster_evidence_id"],
    }
    if set(primary) != set(outputs):
        raise ValueError(
            f"Evidence schema coverage mismatch: missing={sorted(set(outputs) - set(primary))}, "
            f"extra={sorted(set(primary) - set(outputs))}"
        )
    enums: dict[str, list[str]] = {}
    for filename, groups in (
        ("gene_reaction_evidence_matrix.tsv", GENE_GROUPS),
        ("reaction_existence_evidence.tsv", REACTION_GROUPS),
    ):
        for group in groups:
            enums[f"{filename}.{group}_source_run_status"] = ["completed", "not_run_out_of_scope"]
            enums[f"{filename}.{group}_observation_status"] = [
                "support", "no_support", "no_hit", "conflict", "not_applicable"
            ]
            enums[f"{filename}.A_{group[2:].lower()}"] = ["0", "1"]
            enums[f"{filename}.{group}"] = ["", "0.00", "0.25", "0.50", "0.75", "1.00"]
    enums.update({
        "gene_reaction_evidence_matrix.tsv.accepted_current_leaf": ["false", "true"],
        "gene_reaction_evidence_matrix.tsv.current_full_gpr_member": ["false", "true"],
        "gene_reaction_evidence_matrix.tsv.gene_grade": ["A", "B", "C", "D"],
        "gene_reaction_evidence_matrix.tsv.coverage_limited": ["false", "true"],
        "gene_reaction_evidence_matrix.tsv.hard_gate_status": ["pass", "fail"],
        "gene_reaction_evidence_matrix.tsv.gene_support_recommendation": ["candidate_only", "suggest_supported_manual_review"],
        "gene_reaction_evidence_matrix.tsv.review_status": ["scored_requires_manual_decision"],
        "reaction_existence_evidence.tsv.modeling_construct": ["false", "true"],
        "reaction_existence_evidence.tsv.reaction_score_status": ["applicable", "not_applicable_modeling_construct"],
        "reaction_existence_evidence.tsv.direct_species_override": ["false", "true"],
        "reaction_existence_evidence.tsv.hard_gate_status": ["pending", "fail", "not_applicable_modeling_role_gate"],
        "reaction_existence_evidence.tsv.reaction_support_recommendation": ["candidate_only", "suggest_supported_manual_review", "use_modeling_role_gate"],
        "reaction_existence_evidence.tsv.review_status": ["scored_requires_manual_decision", "scored_as_modeling_construct"],
        "modeling_construct_gate.tsv.modeling_role": ["measured_or_documented_exchange", "task_demand", "biomass_assembly", "temporary_sink", "unclassified_modeling_construct"],
        "modeling_construct_gate.tsv.gate_status": ["pass_condition_controlled", "pass_task_scoped", "pass_provisional_topology_only", "fail_unscoped_demand", "fail_unscoped_biomass", "fail_no_explicit_approval_or_expiry", "fail_unclassified", "fail_undocumented_exchange"],
        "modeling_construct_gate.tsv.simulation_action": ["retain_with_gate", "close_or_exclude"],
        "candidate_review_queue.tsv.entity_type": ["gene_reaction"],
        "candidate_review_queue.tsv.gene_grade": ["A", "B", "C", "D"],
        "candidate_review_queue.tsv.hard_gate_status": ["pass", "fail"],
        "candidate_review_queue.tsv.review_status": ["pending_manual_review"],
        "score_decision_ledger.tsv.entity_type": ["gene_reaction"],
        "score_decision_ledger.tsv.grade": ["A", "B", "C", "D"],
        "score_decision_ledger.tsv.recommendation": ["candidate_only", "suggest_supported_manual_review"],
        "score_decision_ledger.tsv.manual_decision": ["pending", "accepted", "blocked", "rejected"],
        "gene_mining_candidates.tsv.orthology_hog_status": ["completed", "not_run_out_of_scope"],
        "gene_mining_candidates.tsv.reviewed_homolog_status": ["completed", "not_run_out_of_scope"],
        "gene_mining_candidates.tsv.curated_hmm_status": ["not_run_out_of_scope"],
        "gene_mining_candidates.tsv.interpro_pfam_status": ["completed", "not_run_out_of_scope"],
        "gene_mining_candidates.tsv.structure_search_status": ["not_run_out_of_scope"],
        "gene_mining_candidates.tsv.length_motif_status": ["completed_from_swissprot_interpro"],
        "gene_mining_candidates.tsv.localization_status": ["completed", "not_run_out_of_scope"],
        "gene_mining_candidates.tsv.tblastn_status": ["not_run_out_of_scope"],
        "gene_mining_candidates.tsv.miniprot_exonerate_status": ["targeted_only_not_global"],
        "gene_mining_candidates.tsv.gene_model_audit_status": ["targeted_only_not_global"],
        "gene_mining_candidates.tsv.omics_support_status": ["not_available"],
        "gene_mining_candidates.tsv.adjudication_status": ["blocked_pending_missing_search_families"],
        "structure_hits.tsv.foldseek_source_run_status": ["not_run_out_of_scope"],
        "structure_hits.tsv.usalign_source_run_status": ["not_run_out_of_scope"],
        "structure_hits.tsv.observation_status": ["not_applicable"],
        "structure_hits.tsv.catalytic_site_status": ["not_evaluated"],
        "structure_hits.tsv.available_for_scoring": ["false", "true"],
        "structure_hits.tsv.decision": ["missing_evidence_not_negative_support"],
        "gpr_proposals.tsv.proposal_status": ["carry_forward_current_unchanged", "pending_manual_review"],
        "gpr_proposals.tsv.complex_gate_status": ["PASS_no_incomplete_complex_logic", "alternative_template_systems_OR", "complete_or_supported_branch_GPR", "incomplete_GPR", "not_recorded"],
        "gene_model_repair_candidates.tsv.validation_status": ["no_repair_required", "requires_transcript_or_read_validation"],
        "reaction_existence_evidence.tsv.v01_simulation_status": ["active", "inactive_retained"],
        "orphan_reaction_registry.tsv.v01_simulation_status": ["active", "inactive_retained"],
        "compartment_assignments.tsv.compartment_consensus_status": ["supported_modern_legacy", "modern_legacy_conflict"],
        "compartment_assignments.tsv.topology_consensus_status": ["supported_modern_legacy", "modern_legacy_conflict"],
        "compartment_assignments.tsv.assignment_status": ["provisional_not_activation_sufficient"],
        "transport_completion.tsv.v02_completion_status": ["candidate_queue_only"],
        "transport_completion.tsv.simulation_gate": ["no_automatic_activation"],
        "complex_completion.tsv.review_status": ["draft_incomplete_missing_complex_leaf"],
        "complex_completion.tsv.v02_completion_status": ["incomplete_blocked"],
        "complex_completion.tsv.simulation_gate": ["blocked"],
        "evidence_score_calibration.tsv.calibration_status": ["not_performed_no_independent_labels"],
        "evidence_scoring_policy.tsv.score_domain": ["gene", "reaction"],
        "reaction_evidence_scoring_policy.tsv.score_domain": ["reaction"],
        "evidence_label_scores.tsv.score_domain": ["gene", "reaction"],
        "evidence_label_scores.tsv.source_run_status": ["completed", "not_run_out_of_scope"],
        "evidence_label_scores.tsv.observation_status": ["support", "no_support", "no_hit", "conflict", "not_applicable"],
        "evidence_label_scores.tsv.availability": ["0", "1"],
        "evidence_source_registry.tsv.source_run_status": ["completed", "not_run_out_of_scope"],
        "atomic_evidence_ledger.tsv.detail_class": ["source_record", "adjudication"],
        "atomic_evidence_ledger.tsv.entity_type": ["gene_reaction", "cluster_gene", "gene", "reaction", "availability_policy", "source_query_audit", "reaction_specific_adjudication"],
        "atomic_evidence_ledger.tsv.group_id": [
            *GENE_GROUPS, *REACTION_GROUPS, "direction_conflict",
            "gene_model_conflict", "paralog_conflict"
        ],
        "atomic_evidence_ledger.tsv.observation_status": ["support", "no_support", "no_hit", "conflict", "not_applicable"],
        "atomic_evidence_ledger.tsv.availability": ["0", "1"],
        "unresolved_cluster_gene_evidence.tsv.mapping_status": ["cluster_level_not_scored"],
    })
    for filename in ("reaction_status_registry.tsv", "accepted_reactions.tsv", "blocked_candidates.tsv", "rejected_reactions.tsv"):
        enums.update({
            f"{filename}.evidence_status": ["Verified", "Supported", "Orphan-biological", "Candidate", "Rejected"],
            f"{filename}.gene_score_status": ["applicable", "not_applicable"],
            f"{filename}.gpr_gate_status": ["pass", "incomplete", "fail", "not_applicable"],
            f"{filename}.legacy_gpr_audit_status": [
                "not_applicable_modeling_construct", "present_requires_removal_review",
                "none_expected", "not_applicable_enzyme_reaction",
            ],
            f"{filename}.simulation_status": ["active", "inactive_retained", "excluded"],
            f"{filename}.decision_status": ["provisional_pending_model_build", "final"],
            f"{filename}.hard_gate_status": ["pending", "fail", "pass_condition_controlled", "pass_task_scoped", "pass_provisional_topology_only", "fail_unscoped_demand", "fail_unscoped_biomass", "fail_no_explicit_approval_or_expiry", "fail_unclassified", "fail_undocumented_exchange"],
        })
    enums.update({
        "curation_decisions.tsv.decision": ["provisional_pending_model_build", "final"],
        "curation_decisions.tsv.evidence_status": ["Verified", "Supported", "Orphan-biological", "Candidate", "Rejected"],
        "curation_decisions.tsv.simulation_status": ["active", "inactive_retained", "excluded"],
        "curation_decisions.tsv.hard_gate_status": ["pending", "fail", "pass_condition_controlled", "pass_task_scoped", "pass_provisional_topology_only", "fail_unscoped_demand", "fail_unscoped_biomass", "fail_no_explicit_approval_or_expiry", "fail_unclassified", "fail_undocumented_exchange"],
    })
    return {
        "schema_version": "1.0.0",
        "tables": {
            name: {"fields": list(fields), "primary_key": primary[name], "row_count": len(rows)}
            for name, (fields, rows) in outputs.items()
        },
        "primary_keys": primary,
        "foreign_keys": [
            {"from": "gene_reaction_evidence_matrix.tsv.reaction_id", "to": "reaction_existence_evidence.tsv.reaction_id"},
            {"from": "reaction_status_registry.tsv.reaction_id", "to": "reaction_existence_evidence.tsv.reaction_id"},
            {"from": "modeling_construct_gate.tsv.reaction_id", "to": "reaction_existence_evidence.tsv.reaction_id"},
            {"from": "orphan_reaction_registry.tsv.reaction_id", "to": "reaction_existence_evidence.tsv.reaction_id"},
            {"from": "gpr_proposals.tsv.reaction_id", "to": "reaction_existence_evidence.tsv.reaction_id"},
            {"from": "curation_decisions.tsv.reaction_id", "to": "reaction_status_registry.tsv.reaction_id"},
            {"from": "accepted_reactions.tsv.reaction_id", "to": "reaction_status_registry.tsv.reaction_id"},
            {"from": "blocked_candidates.tsv.reaction_id", "to": "reaction_status_registry.tsv.reaction_id"},
            {"from": "rejected_reactions.tsv.reaction_id", "to": "reaction_status_registry.tsv.reaction_id"},
            {"from": "gene_model_repair_candidates.tsv.gene_id", "to": "compartment_assignments.tsv.gene_id"},
            {"from": "gene_reaction_evidence_matrix.tsv.gene_id", "to": "compartment_assignments.tsv.gene_id"},
            {"from": "structure_hits.tsv.gene_id", "to": "compartment_assignments.tsv.gene_id"},
            {"from": "transport_completion.tsv.gene_id", "to": "compartment_assignments.tsv.gene_id"},
            {"from": "atomic_evidence_ledger.tsv.source_id", "to": "evidence_source_registry.tsv.source_id"},
            {"from": "atomic_evidence_source_records.tsv.atomic_evidence_id", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id"},
            {"from": "atomic_evidence_adjudications.tsv.atomic_evidence_id", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id"},
            {"from": "unresolved_cluster_gene_evidence.tsv.atomic_evidence_id", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id"},
            {"from": "unresolved_cluster_gene_evidence.tsv.gene_id", "to": "compartment_assignments.tsv.gene_id"},
        ],
        "composite_foreign_keys": [
            {"from_table": "candidate_review_queue.tsv", "from_fields": ["reaction_id", "gene_id"], "to_table": "gene_reaction_evidence_matrix.tsv", "to_fields": ["reaction_id", "gene_id"]},
            {"from_table": "score_decision_ledger.tsv", "from_fields": ["reaction_id", "gene_id"], "to_table": "gene_reaction_evidence_matrix.tsv", "to_fields": ["reaction_id", "gene_id"]},
            {"from_table": "gene_mining_candidates.tsv", "from_fields": ["reaction_id", "gene_id"], "to_table": "gene_reaction_evidence_matrix.tsv", "to_fields": ["reaction_id", "gene_id"]},
        ],
        "multi_value_foreign_keys": [
            {"from": "gene_reaction_evidence_matrix.tsv.atomic_evidence_ids", "delimiter": ";", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id", "allow_empty": False},
            {"from": "gene_reaction_evidence_matrix.tsv.penalty_evidence_ids", "delimiter": ";", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id", "allow_empty": True},
            {"from": "reaction_existence_evidence.tsv.atomic_evidence_ids", "delimiter": ";", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id", "allow_empty": True},
            {"from": "reaction_existence_evidence.tsv.penalty_evidence_ids", "delimiter": ";", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id", "allow_empty": True},
            {"from": "unresolved_cluster_gene_evidence.tsv.candidate_reaction_ids", "delimiter": ";", "to": "reaction_existence_evidence.tsv.reaction_id", "allow_empty": True},
            {"from": "atomic_evidence_ledger.tsv.reaction_id", "delimiter": ";", "to": "reaction_existence_evidence.tsv.reaction_id", "allow_empty": True},
            {"from": "atomic_evidence_ledger.tsv.gene_id", "delimiter": ";", "to": "compartment_assignments.tsv.gene_id", "allow_empty": True},
            {"from": "atomic_evidence_source_records.tsv.parent_atomic_evidence_ids", "delimiter": ";", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id", "allow_empty": True},
            {"from": "atomic_evidence_adjudications.tsv.parent_atomic_evidence_ids", "delimiter": ";", "to": "atomic_evidence_ledger.tsv.atomic_evidence_id", "allow_empty": True},
        ],
        "missing_values": "Empty score means source unavailable or score not applicable; status fields disambiguate it from completed no-support.",
        "enums": enums,
    }


def build_evidence_bundle(root: Path, output_dir: Path) -> dict[str, object]:
    full_path = root / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    baseline_path = root / "reports/hx308-v02-baseline/v01_reaction_baseline.tsv"
    policy_path = root / "config/hx308_v02_evidence_scoring_policy.tsv"
    rules_path = root / "config/hx308_v02_evidence_label_scores.tsv"
    full = load_json_model(full_path)
    baseline = read_tsv(baseline_path)
    localization_manifest = validate_localization_bundle(root)
    if len(baseline) != len(full.reactions) or {row["reaction_id"] for row in baseline} != {reaction.id for reaction in full.reactions}:
        raise ValueError("Evidence baseline must cover every frozen v0.1 Full reaction")
    rules = load_label_rules(rules_path)
    gene_rows, unresolved_clusters = build_gene_matrix(
        root, baseline, full, rules, load_weights(policy_path, "gene")
    )
    reaction_rows = build_reaction_matrix(root, baseline, rules, load_weights(policy_path, "reaction"))
    modeling_gates = build_modeling_gates(root, baseline)
    source_rows, atomic_rows = build_atomic_evidence(
        root, baseline, gene_rows, reaction_rows
    )
    atomic_index, atomic_source_records, atomic_adjudications = (
        normalize_atomic_evidence(atomic_rows)
    )
    external_atoms = {
        row["source_record_locator"]: row["atomic_evidence_id"]
        for row in atomic_rows if row["source_id"] == "SRC002"
    }
    for row in unresolved_clusters:
        row["atomic_evidence_id"] = external_atoms[
            row["source_record_locator"].rsplit("#", 1)[-1]
        ]
    secondary = build_secondary_outputs(root, baseline, gene_rows, reaction_rows, modeling_gates)
    output_dir.mkdir(parents=True, exist_ok=True)
    policy_rows = read_tsv(policy_path)
    reaction_policy = [row for row in policy_rows if row["score_domain"] == "reaction"]
    label_rows = read_tsv(rules_path)
    outputs: dict[str, tuple[Sequence[str], list[dict[str, str]]]] = {
        "gene_reaction_evidence_matrix.tsv": (GENE_FIELDS, gene_rows),
        "reaction_existence_evidence.tsv": (REACTION_FIELDS, reaction_rows),
        "modeling_construct_gate.tsv": (tuple(modeling_gates[0]), modeling_gates),
        "evidence_scoring_policy.tsv": (tuple(policy_rows[0]), policy_rows),
        "reaction_evidence_scoring_policy.tsv": (tuple(reaction_policy[0]), reaction_policy),
        "evidence_label_scores.tsv": (tuple(label_rows[0]), label_rows),
        "evidence_source_registry.tsv": (tuple(source_rows[0]), source_rows),
        "atomic_evidence_ledger.tsv": (tuple(atomic_index[0]), atomic_index),
        "atomic_evidence_source_records.tsv": (
            tuple(atomic_source_records[0]), atomic_source_records
        ),
        "atomic_evidence_adjudications.tsv": (
            tuple(atomic_adjudications[0]), atomic_adjudications
        ),
        "unresolved_cluster_gene_evidence.tsv": (
            tuple(unresolved_clusters[0]), unresolved_clusters
        ),
        **secondary,
    }
    for name, (fields, rows) in outputs.items():
        write_tsv(output_dir / name, fields, rows)
    write_json(output_dir / "evidence_bundle_schema.json", _schema(outputs))
    casebook = """# iHX308 v0.2 priority gap casebook

This casebook indexes every P0/P1 gene--reaction candidate in
`gene_mining_candidates.tsv`. A missing structure, HMM, genome-alignment, or
omics source is recorded as unavailable and blocks promotion; it is never
treated as biological no-support. Pfa/FAS gene-model findings are frozen in
`gene_model_repair_candidates.tsv`, while incomplete mandatory complexes and
transport candidates remain blocked in their dedicated ledgers.

The current evidence pass is deliberately non-activating. Scores rank manual
review; canonical model membership and bounds are decided in the later model
registry build after chemistry, direction, compartment, transport, complex,
and network-safety gates.
"""
    (output_dir / "priority_gap_casebook.md").write_text(casebook, encoding="utf-8")
    readme = f"""# iHX308 v0.2 evidence, mining, and status bundle

This bundle scores {len(gene_rows)} unambiguous gene--reaction pairs and all
{len(reaction_rows)} frozen v0.1 Full reactions. An additional
{len(unresolved_clusters)} cluster-level gene records remain explicitly
unresolved instead of being assigned to an arbitrary compartment-specific
reaction. Gene support and reaction existence are separate. A completed
no-hit source remains `completed + no_hit` but is excluded from coverage with
availability zero and no score. Unavailable structure search is
`not_run_out_of_scope + not_applicable`, also with no fabricated negative score.

The reaction status registry is provisional and non-activating. Modeling
constructs use `modeling_construct_gate.tsv`, never receive biological
reaction scores, and are closed when their role gate fails. Existing GPRs are
copied byte-for-byte; candidate inventories never invent Boolean logic.
The context axis uses the completed DeepLoc 2.1, TargetP 2.0 Non-plant and
SignalP 6.0i Fast/Eukarya baselines plus the completed DeepLoc Accurate and
TargetP Long forced-review outputs. SignalP slow_sequential remains an explicit
review-only model gap and is never recoded as an unlicensed baseline.
`atomic_evidence_ledger.tsv` is the normalized foreign-key index;
`atomic_evidence_source_records.tsv` preserves raw source rows and metrics,
while `atomic_evidence_adjudications.tsv` records reaction-specific expected
targets, comparison rules, parent atoms, and support/conflict outcomes.
This normalization is lossless. File size is never a reason to delete evidence,
sample rows, simplify model chemistry, or reduce numerical precision. The
repository has no custom scientific-artifact size ceiling; every committed
artifact is verified by its complete byte count and SHA-256.
Rebuild with:

```bash
python scripts/build_hx308_v02_evidence.py
```
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.name: {"sha256": sha256(path), "bytes": path.stat().st_size}
        for path in sorted(output_dir.iterdir())
        if path.name != "evidence_manifest.json"
    }
    input_paths = [
        full_path, baseline_path, policy_path, rules_path,
        root / "reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv",
        root / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv",
        root / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
        root / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv",
        root / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv",
        root / "reports/hx308-v02-localization/localization_consensus.tsv",
        root / "reports/hx308-v02-localization/localization_manifest.json",
        root / "reports/hx308-v02-localization/localization_conflicts.tsv",
        root / "reports/hx308-v02-localization/localization_review_queue.tsv",
        root / "reports/hx308-v02-blueprint-crosswalk/reaction_crosswalk.tsv",
        root / "reports/hx308-v02-reference-models/reference_model_registry.tsv",
        root / "config/hx308_stage1_media_exchange_mapping.tsv",
        root / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv",
        root / "reports/hx308-gpr/transport-complex-completion/transport_candidate_triage.tsv",
        root / "reports/hx308-gpr/transport-complex-completion/incomplete_complex_queue.tsv",
    ]
    manifest = {
        "schema_version": "1.0.0", "freeze_date": FREEZE_DATE,
        "qa_status": "PASS_WITH_DECLARED_EVIDENCE_GAPS",
        "build_command": "python scripts/build_hx308_v02_evidence.py",
        "counts": {
            "gene_reaction_pairs": len(gene_rows), "reaction_rows": len(reaction_rows),
            "modeling_constructs": len(modeling_gates),
            "gene_grades": dict(sorted(Counter(row["gene_grade"] for row in gene_rows).items())),
            "gene_recommendations": dict(sorted(Counter(row["gene_support_recommendation"] for row in gene_rows).items())),
            "reaction_recommendations": dict(sorted(Counter(row["reaction_support_recommendation"] for row in reaction_rows).items())),
            "status_registry": len(secondary["reaction_status_registry.tsv"][1]),
            "priority_mining_candidates": len(secondary["gene_mining_candidates.tsv"][1]),
            "structure_rows_unavailable": len(secondary["structure_hits.tsv"][1]),
            "atomic_evidence_rows": len(atomic_rows),
            "unresolved_cluster_gene_records": len(unresolved_clusters),
        },
        "claims": {
            "unavailable_source_treated_as_negative": False,
            "score_automatically_activates_reaction": False,
            "structure_search_completed": False,
            "modern_localization_baselines_completed": True,
            "deeploc_accurate_review_completed": True,
            "targetp_long_review_completed": True,
            "signalp_slow_sequential_review_completed": False,
            "provisional_status_is_final_curation": False,
        },
        "localization_qa_status": localization_manifest["qa_status"],
        "inputs": {str(path.relative_to(root)): sha256(path) for path in input_paths},
        "artifacts": artifacts,
        "environment": {
            "python": platform.python_version(),
            "cobra": importlib.metadata.version("cobra"),
        },
    }
    write_json(output_dir / "evidence_manifest.json", manifest)
    return manifest
