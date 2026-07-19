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
