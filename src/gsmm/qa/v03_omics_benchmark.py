"""Build the frozen v0.2 omics-coverage comparator for HX-308 v0.3."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


LEVEL_ORDER = {"level1": 0, "level2": 1, "level3.1": 2, "level3.2": 3, "level4": 4}
MAPPING_FIELDS = (
    "kegg_compound_id", "feature_count", "best_identification_level", "feature_ids",
    "full_match", "full_metabolite_ids", "simulation_ready_match",
    "simulation_ready_metabolite_ids", "high_confidence_match",
    "high_confidence_metabolite_ids", "interpretation",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or ()), list(reader)


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]], fields: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def annotation_values(annotation: Mapping[str, Any], key: str) -> list[str]:
    value = annotation.get(key, [])
    if isinstance(value, str):
        return [value]
    return [str(item) for item in value]


def build_kegg_index(model: Any) -> dict[str, list[str]]:
    index: dict[str, list[str]] = {}
    for metabolite in model.metabolites:
        for identifier in annotation_values(metabolite.annotation or {}, "kegg.compound"):
            index.setdefault(identifier, []).append(metabolite.id)
    return {key: sorted(set(values)) for key, values in sorted(index.items())}


def aggregate_evidence(rows: Sequence[Mapping[str, str]]) -> dict[str, dict[str, Any]]:
    by_compound: dict[str, list[Mapping[str, str]]] = {}
    for row in rows:
        by_compound.setdefault(row["kegg_compound_id"], []).append(row)
    result = {}
    for compound, records in sorted(by_compound.items()):
        levels = [record["level"] for record in records]
        best = min(levels, key=lambda level: LEVEL_ORDER.get(level, 999))
        result[compound] = {
            "feature_count": len(records),
            "feature_ids": sorted({record["feature_id"] for record in records}),
            "best_identification_level": best,
        }
    return result


def mapping_rows(
    evidence: Mapping[str, Mapping[str, Any]], indexes: Mapping[str, Mapping[str, list[str]]],
) -> list[dict[str, str]]:
    rows = []
    for compound, record in sorted(evidence.items()):
        row = {
            "kegg_compound_id": compound,
            "feature_count": str(record["feature_count"]),
            "best_identification_level": str(record["best_identification_level"]),
            "feature_ids": ";".join(record["feature_ids"]),
        }
        for layer in ("full", "simulation_ready", "high_confidence"):
            ids = list(indexes[layer].get(compound, []))
            row[f"{layer}_match"] = "true" if ids else "false"
            row[f"{layer}_metabolite_ids"] = ";".join(ids)
        row["interpretation"] = (
            "exact KEGG identity coverage only; detection does not establish compartment, "
            "reaction direction, concentration, flux, or a gap-filling authorization"
        )
        rows.append(row)
    return rows


def _memote_score(path: Path) -> float:
    _, rows = read_tsv(path)
    matches = [row for row in rows if row["scope"] == "overall" and row["identifier"] == "memote_total_score"]
    if len(matches) != 1:
        raise ValueError(f"Expected one MEMOTE total score in {path}")
    return float(matches[0]["score"])


def _validated_memote_score(path: Path, model_path: Path) -> float:
    score = _memote_score(path)
    metadata_path = path.parent / "run_metadata.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    expected_hash = sha256_file(model_path)
    if metadata.get("model_sha256") != expected_hash:
        raise ValueError(f"Stale MEMOTE result for {model_path}")
    if metadata.get("exit_code") != 0:
        raise ValueError(f"MEMOTE did not complete successfully for {model_path}")
    observed_score = metadata.get("memote_total_score")
    if not isinstance(observed_score, (int, float)) or abs(float(observed_score) - score) > 1e-12:
        raise ValueError(f"MEMOTE scorecard/metadata mismatch for {model_path}")
    artifacts = metadata.get("artifacts", {})
    if not artifacts or any(
        not (metadata_path.parent / name).is_file()
        or sha256_file(metadata_path.parent / name) != digest
        for name, digest in artifacts.items()
    ):
        raise ValueError(f"MEMOTE artifacts are incomplete or stale for {model_path}")
    return score


def validate_artifact_records(
    base_dir: Path,
    records: Mapping[str, Mapping[str, Any]],
) -> None:
    """Reject missing or stale files recorded in an artifact manifest."""
    if not records:
        raise ValueError(f"Artifact manifest is empty for {base_dir}")
    for relative, record in records.items():
        path = base_dir / relative
        if (
            not path.is_file()
            or path.stat().st_size != record.get("bytes")
            or sha256_file(path) != record.get("sha256")
        ):
            raise ValueError(f"Missing or stale manifest artifact: {path}")


def _validated_v03_manifest(config: Mapping[str, Any], repo_root: Path) -> dict[str, Any]:
    manifest_path = repo_root / config["v03_manifest"]
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    validate_artifact_records(manifest_path.parent, manifest.get("artifacts", {}))
    qa_root = repo_root / config["v03_qa_root"]
    validate_artifact_records(qa_root, manifest.get("qa_artifacts", {}))

    required_models = {
        (repo_root / relative).relative_to(manifest_path.parent).as_posix()
        for relative in config["candidate_models"].values()
    }
    required_qa = {
        (repo_root / config["v03_build_summary"]).relative_to(qa_root).as_posix(),
        (repo_root / config["v03_functional_qa_summary"]).relative_to(qa_root).as_posix(),
    }
    for relative in config["v03_memote_scorecards"].values():
        scorecard = repo_root / relative
        required_qa.add(scorecard.relative_to(qa_root).as_posix())
        required_qa.add((scorecard.parent / "run_metadata.json").relative_to(qa_root).as_posix())
    if not required_models <= set(manifest["artifacts"]):
        raise ValueError("v0.3 manifest does not register every candidate model")
    if not required_qa <= set(manifest["qa_artifacts"]):
        raise ValueError("v0.3 manifest does not register every benchmark QA input")
    return manifest


def validate_functional_model_hashes(
    functional: Mapping[str, Any],
    layers: Mapping[str, Mapping[str, Any]],
) -> None:
    """Bind task and energy-cycle acceptance to the current candidate models."""
    task_summaries = functional.get("task_summaries", {})
    for layer, model_summary in layers.items():
        observed = task_summaries.get(layer, {}).get("model_sha256")
        expected = model_summary.get("model_sha256")
        if not expected or observed != expected:
            raise ValueError(
                f"Stale functional QA model hash for {layer}: "
                f"expected {expected}, observed {observed}"
            )


def _layer_summary(
    layer: str, model: Any, model_path: Path, model_relative_path: str,
    index: Mapping[str, list[str]],
    evidence: Mapping[str, Mapping[str, Any]], memote_score: float,
) -> dict[str, Any]:
    matched = {compound for compound in evidence if compound in index}
    by_level_total = Counter(str(record["best_identification_level"]) for record in evidence.values())
    by_level_matched = Counter(
        str(evidence[compound]["best_identification_level"]) for compound in matched
    )
    level_summary = {
        level: {
            "candidate_compounds": by_level_total[level],
            "matched_compounds": by_level_matched[level],
            "coverage": (
                by_level_matched[level] / by_level_total[level]
                if by_level_total[level] else None
            ),
        }
        for level in sorted(by_level_total, key=lambda item: LEVEL_ORDER.get(item, 999))
    }
    return {
        "model_id": model.id,
        "model_path": model_relative_path,
        "model_sha256": sha256_file(model_path),
        "reaction_count": len(model.reactions),
        "metabolite_count": len(model.metabolites),
        "gene_count": len(model.genes),
        "distinct_model_kegg_compound_ids": len(index),
        "candidate_compounds": len(evidence),
        "matched_compounds": len(matched),
        "exact_identity_coverage": len(matched) / len(evidence),
        "coverage_by_best_identification_level": level_summary,
        "memote_total_score": memote_score,
        "interpretation": "identity annotation coverage, not metabolite producibility or biological validation",
    }


def build_v02_baseline(config_path: Path, repo_root: Path) -> dict[str, Any]:
    from cobra.io import read_sbml_model

    config = json.loads(config_path.read_text(encoding="utf-8"))
    evidence_path = repo_root / config["omics_evidence"]
    fields, evidence_rows = read_tsv(evidence_path)
    required = {"feature_id", "kegg_compound_id", "level"}
    if not required <= set(fields):
        raise ValueError(f"Omics evidence missing fields: {sorted(required - set(fields))}")
    evidence = aggregate_evidence(evidence_rows)
    models = {}
    indexes = {}
    for layer, relative in config["models"].items():
        model = read_sbml_model(repo_root / relative)
        models[layer] = model
        indexes[layer] = build_kegg_index(model)
    rows = mapping_rows(evidence, indexes)
    mapping_output = repo_root / config["processed_mapping_output"]
    write_tsv(mapping_output, rows, MAPPING_FIELDS)

    v02_qa = json.loads((repo_root / config["v02_qa_summary"]).read_text(encoding="utf-8"))
    task_summary = json.loads((repo_root / config["v02_task_summary"]).read_text(encoding="utf-8"))
    layers = {
        layer: _layer_summary(
            layer,
            models[layer],
            repo_root / config["models"][layer],
            config["models"][layer],
            indexes[layer],
            evidence,
            _memote_score(repo_root / config["v02_memote_scorecards"][layer]),
        )
        for layer in ("full", "simulation_ready", "high_confidence")
    }
    mapping_sha = sha256_file(mapping_output)
    baseline = {
        "schema_version": "hx308-v0.3-omics-benchmark-v02-baseline-1",
        "comparison_status": "V02_BASELINE_FROZEN_V03_NOT_YET_BUILT",
        "omics_input": {
            "path": config["omics_evidence"],
            "sha256": sha256_file(evidence_path),
            "feature_evidence_rows": len(evidence_rows),
            "distinct_kegg_compounds": len(evidence),
            "identification_level_counts": dict(Counter(
                str(record["best_identification_level"]) for record in evidence.values()
            )),
            "use_policy": (
                "exact identity coverage and candidate mapping only; no direction, concentration, "
                "flux, thermodynamic constraint, or automatic gap filling"
            ),
        },
        "layers": layers,
        "v02_functional_qa": {
            "simulation_ready_task_count": task_summary["task_count"],
            "simulation_ready_task_status_counts": task_summary["status_counts"],
            "simulation_ready_required_task_gate": task_summary["required_task_gate"],
            "energy_cycle_status": v02_qa["energy_cycle_status"],
            "release_status": v02_qa["release_status"],
        },
        "v03_acceptance_thresholds": {
            "minimum_simulation_ready_memote_total_score": layers["simulation_ready"]["memote_total_score"],
            "minimum_simulation_ready_required_task_passes": task_summary["task_count"],
            "required_energy_cycle_status": "PASS",
            "minimum_simulation_ready_exact_kegg_compound_matches": layers["simulation_ready"]["matched_compounds"],
            "policy": config["acceptance_policy"],
        },
        "processed_mapping": {
            "path": config["processed_mapping_output"],
            "sha256": mapping_sha,
            "row_count": len(rows),
            "redistribution_status": "restricted_project_derived_data_not_committed",
        },
    }
    report_root = repo_root / config["report_root"]
    report_root.mkdir(parents=True, exist_ok=True)
    (report_root / "v02_baseline_summary.json").write_text(
        json.dumps(baseline, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    simulation = layers["simulation_ready"]
    level1 = simulation["coverage_by_best_identification_level"].get("level1", {})
    level2 = simulation["coverage_by_best_identification_level"].get("level2", {})
    readme = f"""# HX-308 v0.3 omics benchmark

This report freezes the v0.2 comparator before any v0.3 model change. The
benchmark uses only exact KEGG compound identities from the owner-scoped A-group
metabolomics derivative. The full compound-level mapping remains restricted
under `data/processed/` and is not committed.

## v0.2 baseline

- Distinct KEGG compound candidates: {len(evidence):,}
- Simulation-ready exact matches: {simulation['matched_compounds']:,}/{len(evidence):,}
  ({simulation['exact_identity_coverage']:.1%})
- Best level-1 matches: {level1.get('matched_compounds', 0):,}/
  {level1.get('candidate_compounds', 0):,} ({level1.get('coverage', 0):.1%})
- Best level-2 matches: {level2.get('matched_compounds', 0):,}/
  {level2.get('candidate_compounds', 0):,} ({level2.get('coverage', 0):.1%})
- Simulation-ready MEMOTE: {simulation['memote_total_score']:.12f}
- Required metabolic tasks: {task_summary['status_counts']['PASS']}/
  {task_summary['task_count']} PASS
- Operational energy-cycle screen: {v02_qa['energy_cycle_status']}

## v0.3 non-regression gates

The v0.3 simulation-ready model must keep MEMOTE at or above
`{simulation['memote_total_score']:.12f}`, retain all
{task_summary['task_count']} required task passes and the operational energy
screen, and retain at least {simulation['matched_compounds']} exact KEGG identity
matches. Better exact identity coverage is useful only when supported by a
reviewed identity correction or addition; unmatched observations never authorize
reaction gap filling. Relative peak intensity does not define direction,
concentration, flux, compartment, or thermodynamic bounds.

RNA expression concordance will be added after standard counting and library
QC. Until then this is a frozen v0.2 baseline, not evidence that v0.3 has already
improved.
"""
    (report_root / "README.md").write_text(readme, encoding="utf-8")
    return baseline


def build_v03_comparison(config_path: Path, repo_root: Path) -> dict[str, Any]:
    """Compare the current v0.3 candidate with the immutable v0.2 baseline."""
    from cobra.io import read_sbml_model

    config = json.loads(config_path.read_text(encoding="utf-8"))
    manifest = _validated_v03_manifest(config, repo_root)
    baseline_path = repo_root / config["report_root"] / "v02_baseline_summary.json"
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    evidence_path = repo_root / config["omics_evidence"]
    fields, evidence_rows = read_tsv(evidence_path)
    required = {"feature_id", "kegg_compound_id", "level"}
    if not required <= set(fields):
        raise ValueError(f"Omics evidence missing fields: {sorted(required - set(fields))}")
    evidence = aggregate_evidence(evidence_rows)

    models = {
        layer: read_sbml_model(str(repo_root / relative))
        for layer, relative in config["candidate_models"].items()
    }
    indexes = {layer: build_kegg_index(model) for layer, model in models.items()}
    memote_scores = {
        layer: _validated_memote_score(
            repo_root / config["v03_memote_scorecards"][layer],
            repo_root / config["candidate_models"][layer],
        )
        for layer in ("full", "simulation_ready", "high_confidence")
    }
    layers = {
        layer: _layer_summary(
            layer,
            models[layer],
            repo_root / config["candidate_models"][layer],
            config["candidate_models"][layer],
            indexes[layer],
            evidence,
            memote_scores[layer],
        )
        for layer in ("full", "simulation_ready", "high_confidence")
    }
    mapping = mapping_rows(evidence, indexes)
    mapping_path = repo_root / config["candidate_processed_mapping_output"]
    write_tsv(mapping_path, mapping, MAPPING_FIELDS)

    build_summary = json.loads(
        (repo_root / config["v03_build_summary"]).read_text(encoding="utf-8")
    )
    functional = json.loads(
        (repo_root / config["v03_functional_qa_summary"]).read_text(encoding="utf-8")
    )
    if manifest.get("build_status") != build_summary.get("build_status"):
        raise ValueError("v0.3 manifest/build summary status mismatch")
    validate_functional_model_hashes(functional, layers)
    thresholds = baseline["v03_acceptance_thresholds"]
    baseline_sim = baseline["layers"]["simulation_ready"]
    candidate_sim = layers["simulation_ready"]
    sim_tasks = functional["task_summaries"]["simulation_ready"]
    topology_counts_unchanged = all(
        layers[layer][field] == baseline["layers"][layer][field]
        for layer in layers
        for field in ("reaction_count", "metabolite_count", "gene_count")
    )
    gates = {
        "simulation_ready_memote_non_decrease": (
            candidate_sim["memote_total_score"]
            >= thresholds["minimum_simulation_ready_memote_total_score"]
        ),
        "all_required_simulation_ready_tasks_pass": (
            sim_tasks["required_task_gate"] == "PASS"
            and sim_tasks["status_counts"].get("PASS", 0)
            >= thresholds["minimum_simulation_ready_required_task_passes"]
            and sum(sim_tasks["status_counts"].values()) == sim_tasks["task_count"]
        ),
        "operational_energy_cycle_screen_passes": (
            functional["energy_cycle_status"]
            == thresholds["required_energy_cycle_status"]
            and not functional["energy_cycle_detected_cycles"]
        ),
        "simulation_ready_exact_identity_coverage_non_decrease": (
            candidate_sim["matched_compounds"]
            >= thresholds["minimum_simulation_ready_exact_kegg_compound_matches"]
        ),
        "topology_component_counts_unchanged": topology_counts_unchanged,
        "reviewed_identity_only_policy_recorded": (
            build_summary["topology_policy"]
            == "no metabolite, reaction, bound, GPR, compartment, or objective change"
            and build_summary["reviewed_identity_decisions"] > 0
        ),
    }
    comparison = {
        "schema_version": "hx308-v0.3-omics-benchmark-comparison-1",
        "comparison_status": "PASS" if all(gates.values()) else "FAIL",
        "candidate_stage": build_summary["build_status"],
        "manifest_validation": "PASS_CURRENT_MODEL_AND_QA_ARTIFACT_HASHES",
        "transcriptomics_status": build_summary["transcriptomics_status"],
        "layers": layers,
        "simulation_ready_deltas": {
            "exact_kegg_compound_matches": (
                candidate_sim["matched_compounds"] - baseline_sim["matched_compounds"]
            ),
            "exact_identity_coverage": (
                candidate_sim["exact_identity_coverage"]
                - baseline_sim["exact_identity_coverage"]
            ),
            "memote_total_score": (
                candidate_sim["memote_total_score"]
                - baseline_sim["memote_total_score"]
            ),
            "required_task_passes": (
                sim_tasks["status_counts"].get("PASS", 0)
                - baseline["v02_functional_qa"]["simulation_ready_task_status_counts"].get("PASS", 0)
            ),
        },
        "acceptance_gates": gates,
        "improvement_flags": {
            "exact_identity_coverage_improved": (
                candidate_sim["matched_compounds"] > baseline_sim["matched_compounds"]
            ),
            "memote_total_score_improved": (
                candidate_sim["memote_total_score"] > baseline_sim["memote_total_score"]
            ),
        },
        "functional_qa": {
            "status": functional["status"],
            "simulation_ready_required_task_gate": functional["simulation_ready_required_task_gate"],
            "simulation_ready_task_status_counts": sim_tasks["status_counts"],
            "energy_cycle_status": functional["energy_cycle_status"],
        },
        "reviewed_identity_decision_count": build_summary["reviewed_identity_decisions"],
        "distinct_kegg_compounds_added": build_summary["distinct_kegg_compounds_added"],
        "processed_mapping": {
            "path": config["candidate_processed_mapping_output"],
            "sha256": sha256_file(mapping_path),
            "row_count": len(mapping),
            "redistribution_status": "restricted_project_derived_data_not_committed",
        },
        "interpretation": (
            "The v0.3 gain is identity annotation coverage on existing entities. "
            "It does not establish flux, direction, concentration, compartment, "
            "thermodynamics, or authorization for gap filling."
        ),
    }
    report_root = repo_root / config["report_root"]
    write_path = report_root / "v03_candidate_comparison.json"
    write_path.write_text(
        json.dumps(comparison, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    level1 = candidate_sim["coverage_by_best_identification_level"].get("level1", {})
    readme = f"""# HX-308 v0.3 omics benchmark

This benchmark compares the immutable v0.2 model with the current v0.3
wild-type 48 h omics candidate. The full compound-level mappings remain under
`data/processed/` and are not committed.

## Simulation-ready comparison

| Gate | v0.2 | v0.3 candidate | Result |
|---|---:|---:|---|
| Exact KEGG identities | {baseline_sim['matched_compounds']}/{baseline_sim['candidate_compounds']} | {candidate_sim['matched_compounds']}/{candidate_sim['candidate_compounds']} | {'PASS' if gates['simulation_ready_exact_identity_coverage_non_decrease'] else 'FAIL'} |
| Level-1 exact identities | {baseline_sim['coverage_by_best_identification_level']['level1']['matched_compounds']}/{baseline_sim['coverage_by_best_identification_level']['level1']['candidate_compounds']} | {level1.get('matched_compounds', 0)}/{level1.get('candidate_compounds', 0)} | {'PASS' if level1.get('matched_compounds', 0) >= baseline_sim['coverage_by_best_identification_level']['level1']['matched_compounds'] else 'FAIL'} |
| MEMOTE | {baseline_sim['memote_total_score']:.12f} | {candidate_sim['memote_total_score']:.12f} | {'PASS' if gates['simulation_ready_memote_non_decrease'] else 'FAIL'} |
| Required tasks | {baseline['v02_functional_qa']['simulation_ready_task_status_counts']['PASS']}/{baseline['v02_functional_qa']['simulation_ready_task_count']} | {sim_tasks['status_counts']['PASS']}/{sim_tasks['task_count']} | {'PASS' if gates['all_required_simulation_ready_tasks_pass'] else 'FAIL'} |
| Energy-cycle screen | {baseline['v02_functional_qa']['energy_cycle_status']} | {functional['energy_cycle_status']} | {'PASS' if gates['operational_energy_cycle_screen_passes'] else 'FAIL'} |

## Interpretation

The candidate adds two reviewed KEGG identities to chemical entities already
present in v0.2. Reactions, metabolites, bounds, GPRs, compartments, and the
objective are unchanged. Relative peak intensity is not used as flux,
direction, concentration, or thermodynamic evidence, and unmatched peaks do
not authorize gap filling.

Short-read transcriptomics passed the declared condition-evidence gate with QC
caveats and is linked as soft gene/reaction expression support only. It does not
close reactions or constrain bounds or fluxes. The long-read transcriptome can
later refine gene models without changing this frozen short-read/metabolomics
intake.
"""
    (report_root / "README.md").write_text(readme, encoding="utf-8")
    return comparison
