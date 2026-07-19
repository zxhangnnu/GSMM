"""Build the omics-supported iHX308 v0.3 candidate from frozen v0.2.

This first v0.3 build stage is deliberately topology-preserving. It may add a
reviewed external identifier to an already present chemical entity only when
the frozen chemistry reconciliation and the owner-scoped WT 48 h
metabolomics evidence agree. Relative intensity is never translated into a
reaction direction, flux, concentration, thermodynamic bound, compartment, or
gap-filling decision.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.metadata
import json
import platform
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import cobra
from cobra.io.mat import create_mat_dict
from scipy import io as scipy_io
from scipy import sparse as scipy_sparse

from gsmm.qa.sbml import audit_sbml_fbc_roundtrip, sha256_file


FREEZE_DATE = "2026-07-19"
SOURCE_LAYER_FILES = {
    "full": "iHX308-GENRE-v0.2-full.xml",
    "simulation_ready": "iHX308-GEM-v0.2-simulation-ready.xml",
    "high_confidence": "iHX308-GEM-v0.2-high-confidence.xml",
}
LAYER_FILES = {
    "full": "iHX308-GENRE-v0.3-full.xml",
    "simulation_ready": "iHX308-GEM-v0.3-simulation-ready.xml",
    "high_confidence": "iHX308-GEM-v0.3-high-confidence.xml",
}
MODEL_IDS = {
    "full": "iHX308_GENRE_v0_3_full",
    "simulation_ready": "iHX308_GEM_v0_3_simulation_ready",
    "high_confidence": "iHX308_GEM_v0_3_high_confidence",
}
DECISION_FIELDS = (
    "decision_id", "kegg_compound_id", "metabolite_base_id",
    "allowed_target_ids", "allowed_formulas", "required_full_targets",
    "required_simulation_ready_targets", "required_high_confidence_targets",
    "required_omics_level", "identity_evidence", "omics_use_policy",
    "action", "rationale",
)
LEDGER_FIELDS = (
    "decision_id", "layer", "metabolite_id", "metabolite_name", "formula",
    "charge", "compartment", "kegg_compound_id", "prior_kegg_annotation",
    "final_kegg_annotation", "omics_best_level", "omics_feature_count",
    "identity_evidence", "omics_use_policy", "action", "status",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Missing TSV header: {path}")
        return list(reader)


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
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _split(value: str) -> list[str]:
    return [item for item in value.split(";") if item]


def _annotation_values(value: object) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    if isinstance(value, (list, tuple, set)):
        return [str(item) for item in value]
    raise ValueError(f"Unsupported annotation value: {value!r}")


def _aggregate_omics(rows: Sequence[Mapping[str, str]]) -> dict[str, dict[str, Any]]:
    level_order = {"level1": 0, "level2": 1, "level3.1": 2, "level3.2": 3, "level4": 4}
    grouped: dict[str, list[Mapping[str, str]]] = {}
    for row in rows:
        compound = row.get("kegg_compound_id", "")
        if compound:
            grouped.setdefault(compound, []).append(row)
    output: dict[str, dict[str, Any]] = {}
    for compound, records in grouped.items():
        levels = [record.get("level", "") for record in records]
        output[compound] = {
            "best_level": min(levels, key=lambda item: level_order.get(item, 999)),
            "feature_count": len({record.get("feature_id", "") for record in records}),
            "formulas": sorted({record.get("formula", "") for record in records if record.get("formula", "")}),
        }
    return output


def _reaction_signature(model: Any) -> dict[str, tuple[object, ...]]:
    return {
        reaction.id: (
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            str(reaction.gpr),
            tuple(sorted((metabolite.id, float(coefficient)) for metabolite, coefficient in reaction.metabolites.items())),
        )
        for reaction in model.reactions
    }


def _component_signature(model: Any) -> dict[str, object]:
    return {
        "reaction_signatures": _reaction_signature(model),
        "metabolites": {
            metabolite.id: (
                metabolite.name,
                metabolite.formula,
                metabolite.charge,
                metabolite.compartment,
            )
            for metabolite in model.metabolites
        },
        "genes": sorted(gene.id for gene in model.genes),
        "objective": str(model.objective.expression),
    }


def _validate_decisions(
    rows: Sequence[Mapping[str, str]],
    omics: Mapping[str, Mapping[str, Any]],
) -> list[dict[str, str]]:
    if not rows or any(tuple(row) != DECISION_FIELDS for row in rows):
        raise ValueError("v0.3 metabolite identity decision schema mismatch")
    if len({row["decision_id"] for row in rows}) != len(rows):
        raise ValueError("v0.3 metabolite identity decision IDs must be unique")
    if len({row["kegg_compound_id"] for row in rows}) != len(rows):
        raise ValueError("One reviewed decision per KEGG compound is required")
    for row in rows:
        compound = row["kegg_compound_id"]
        if row["action"] != "add_kegg_annotation_to_existing_entity":
            raise ValueError(f"Unsupported v0.3 action for {row['decision_id']}")
        if compound not in omics:
            raise ValueError(f"Reviewed compound is absent from frozen WT evidence: {compound}")
        if omics[compound]["best_level"] != row["required_omics_level"]:
            raise ValueError(f"Omics identification level mismatch for {compound}")
        if not row["identity_evidence"] or not row["rationale"]:
            raise ValueError(f"Identity evidence and rationale are required for {compound}")
        if "not_compartment_direction_concentration_or_flux" not in row["omics_use_policy"]:
            raise ValueError(f"Conservative omics policy is required for {compound}")
    return [dict(row) for row in rows]


def _apply_layer_decisions(
    model: Any,
    layer: str,
    decisions: Sequence[Mapping[str, str]],
    omics: Mapping[str, Mapping[str, Any]],
) -> list[dict[str, str]]:
    ledger: list[dict[str, str]] = []
    present_ids = {metabolite.id for metabolite in model.metabolites}
    required_field = f"required_{layer}_targets"
    for decision in decisions:
        allowed = set(_split(decision["allowed_target_ids"]))
        required = set(_split(decision[required_field]))
        observed = present_ids.intersection(allowed)
        if observed != required:
            raise ValueError(
                f"{layer} targets for {decision['decision_id']} changed: "
                f"expected {sorted(required)}, observed {sorted(observed)}"
            )
        allowed_formulas = set(_split(decision["allowed_formulas"]))
        neutral_formula = max(omics[decision["kegg_compound_id"]]["formulas"], key=len)
        if neutral_formula not in allowed_formulas:
            raise ValueError(f"Omics formula is inconsistent for {decision['decision_id']}")
        for metabolite_id in sorted(observed):
            metabolite = model.metabolites.get_by_id(metabolite_id)
            if metabolite.id.split("[")[0] != decision["metabolite_base_id"]:
                raise ValueError(f"Base identity mismatch for {metabolite.id}")
            if metabolite.formula not in allowed_formulas:
                raise ValueError(f"Formula mismatch for {metabolite.id}: {metabolite.formula}")
            annotation = dict(metabolite.annotation or {})
            prior = sorted(set(_annotation_values(annotation.get("kegg.compound"))))
            compound = decision["kegg_compound_id"]
            if prior and prior != [compound]:
                raise ValueError(
                    f"Conflicting KEGG annotation for {metabolite.id}: {prior} vs {compound}"
                )
            annotation["kegg.compound"] = compound
            metabolite.annotation = annotation
            ledger.append({
                "decision_id": decision["decision_id"],
                "layer": layer,
                "metabolite_id": metabolite.id,
                "metabolite_name": metabolite.name,
                "formula": metabolite.formula or "",
                "charge": "" if metabolite.charge is None else str(metabolite.charge),
                "compartment": metabolite.compartment,
                "kegg_compound_id": compound,
                "prior_kegg_annotation": ";".join(prior),
                "final_kegg_annotation": compound,
                "omics_best_level": str(omics[compound]["best_level"]),
                "omics_feature_count": str(omics[compound]["feature_count"]),
                "identity_evidence": decision["identity_evidence"],
                "omics_use_policy": decision["omics_use_policy"],
                "action": decision["action"],
                "status": "APPLIED_EXISTING_ENTITY_ONLY",
            })
    return ledger


def _normalize_mat_header(path: Path) -> None:
    header = (
        b"MATLAB 5.0 MAT-file, Platform: GSMM reproducible build, "
        b"Created on: 1970-01-01 00:00:00 UTC"
    )
    with path.open("r+b") as handle:
        handle.write(header.ljust(116, b" "))


def _write_layer_models(models: Mapping[str, Any], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for layer, model in models.items():
        xml_path = output_dir / LAYER_FILES[layer]
        stem = output_dir / xml_path.name.removesuffix(".xml")
        cobra.io.write_sbml_model(model, str(xml_path))
        cobra.io.save_json_model(model, str(stem) + ".json", pretty=True)
        mat = create_mat_dict(model)
        for key, value in tuple(mat.items()):
            if scipy_sparse.issparse(value):
                value = value.tocsc()
                value.sum_duplicates()
                value.sort_indices()
                mat[key] = value
        scipy_io.savemat(
            Path(str(stem) + ".mat"),
            {str(model.id): dict(sorted(mat.items()))},
            appendmat=True,
            oned_as="column",
        )
        _normalize_mat_header(Path(str(stem) + ".mat"))


def _artifact_manifest(directory: Path, *, exclude: set[str] | None = None) -> dict[str, object]:
    excluded = exclude or set()
    return {
        path.relative_to(directory).as_posix(): {
            "sha256": sha256_file(path),
            "bytes": path.stat().st_size,
        }
        for path in sorted(directory.rglob("*"))
        if path.is_file() and path.relative_to(directory).as_posix() not in excluded
    }


def refresh_v03_manifest_qa_artifacts(model_dir: Path, report_dir: Path) -> dict[str, object]:
    """Refresh QA hashes after task or MEMOTE outputs are written."""
    manifest_path = model_dir / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError(f"v0.3 model manifest is absent: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["qa_artifacts"] = _artifact_manifest(report_dir)
    write_json(manifest_path, manifest)
    return manifest


def build_v03_omics_candidate(
    root: Path,
    model_dir: Path,
    report_dir: Path,
) -> dict[str, object]:
    source_dir = root / "models/hx308/stage1/v0.2"
    decision_path = root / "config/hx308_v03_metabolite_identity_decisions.tsv"
    omics_path = root / "data/processed/hx308/v03/omics/metabolomics/wt48_kegg_feature_evidence.tsv"
    expression_summary_path = root / "reports/hx308-v03-expression-evidence/summary.json"
    decisions = read_tsv(decision_path)
    omics_rows = read_tsv(omics_path)
    omics = _aggregate_omics(omics_rows)
    decisions = _validate_decisions(decisions, omics)
    expression_summary: dict[str, Any] | None = None
    if expression_summary_path.is_file():
        expression_summary = json.loads(expression_summary_path.read_text(encoding="utf-8"))
        if (
            expression_summary.get("status") != "PASS"
            or expression_summary.get("model_gene_mapping_fraction") != 1.0
            or expression_summary.get("integration_policy", {}).get("model_change")
            != "none; evidence tables are linked without changing topology, GPRs, or bounds"
        ):
            raise ValueError("Expression evidence is not ready for topology-preserving integration")
        for field in ("gene_evidence", "reaction_evidence"):
            restricted = expression_summary["restricted_outputs"]
            evidence_path = root / restricted[field]
            if (
                not evidence_path.is_file()
                or sha256_file(evidence_path) != restricted[f"{field}_sha256"]
            ):
                raise ValueError(f"Expression evidence hash mismatch: {field}")

    transcriptomics_status = (
        "reviewed_condition_evidence_tables_only"
        if expression_summary is not None
        else "pending_standard_quantification_and_replicate_QC"
    )
    build_status = (
        "PASS_OMICS_INTEGRATED"
        if expression_summary is not None
        else "PASS_METABOLOMICS_INTEGRATED_TRANSCRIPTOMICS_PENDING"
    )

    models: dict[str, Any] = {}
    source_signatures: dict[str, dict[str, object]] = {}
    source_hashes: dict[str, str] = {}
    ledger: list[dict[str, str]] = []
    for layer, filename in SOURCE_LAYER_FILES.items():
        source_path = source_dir / filename
        source_hashes[layer] = sha256_file(source_path)
        model = cobra.io.read_sbml_model(str(source_path))
        source_signatures[layer] = _component_signature(model)
        ledger.extend(_apply_layer_decisions(model, layer, decisions, omics))
        model.id = MODEL_IDS[layer]
        model.name = LAYER_FILES[layer].removesuffix(".xml")
        annotation = dict(model.annotation or {})
        annotation.update({
            "hx308.version": "0.3",
            "hx308.parent_version": "0.2",
            "hx308.layer": layer,
            "hx308.omics_condition": "wild_type_48h",
            "hx308.metabolomics_integration": "reviewed_identity_annotations_only",
            "hx308.transcriptomics_integration": transcriptomics_status,
            "hx308.transcriptomics_evidence_summary": (
                "reports/hx308-v03-expression-evidence/summary.json"
                if expression_summary is not None else "pending"
            ),
            "hx308.build_status": (
                "omics_integrated_evidence_tables_no_flux_constraints"
                if expression_summary is not None
                else "metabolomics_integrated_transcriptomics_pending"
            ),
        })
        model.annotation = annotation
        if _component_signature(model) != source_signatures[layer]:
            raise ValueError(f"Topology or component attributes changed in {layer}")
        models[layer] = model

    model_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)
    _write_layer_models(models, model_dir)

    roundtrip: dict[str, object] = {}
    for layer, filename in LAYER_FILES.items():
        output_path = model_dir / filename
        reloaded = cobra.io.read_sbml_model(str(output_path))
        if _component_signature(reloaded) != source_signatures[layer]:
            raise ValueError(f"Serialized v0.3 component signature changed in {layer}")
        audit = audit_sbml_fbc_roundtrip(output_path)
        if audit["status"] != "PASS":
            raise ValueError(f"SBML round-trip audit failed in {layer}")
        roundtrip[layer] = audit
        write_json(report_dir / f"sbml_roundtrip_{layer}.json", audit)

    write_tsv(report_dir / "metabolite_identity_ledger.tsv", LEDGER_FIELDS, ledger)
    summary = {
        "schema_version": "hx308-v0.3-omics-model-build-1",
        "build_status": build_status,
        "topology_policy": "no metabolite, reaction, bound, GPR, compartment, or objective change",
        "omics_condition": "wild_type_48h",
        "reviewed_identity_decisions": len(decisions),
        "annotation_applications": len(ledger),
        "applications_by_layer": dict(Counter(row["layer"] for row in ledger)),
        "distinct_kegg_compounds_added": sorted({row["kegg_compound_id"] for row in ledger}),
        "transcriptomics_status": transcriptomics_status,
        "expression_evidence_summary": (
            {
                "path": expression_summary_path.relative_to(root).as_posix(),
                "sha256": sha256_file(expression_summary_path),
                "model_gene_mapping_fraction": expression_summary["model_gene_mapping_fraction"],
                "gpr_reactions_with_complete_quantification": expression_summary["model_reactions"]["all_gpr_genes_quantified"],
                "integration_policy": expression_summary["integration_policy"],
            }
            if expression_summary is not None else None
        ),
        "restricted_omics_input": {
            "path": omics_path.relative_to(root).as_posix(),
            "sha256": sha256_file(omics_path),
            "redistribution_status": "restricted_project_derived_data_not_committed",
        },
        "source_model_sha256": source_hashes,
        "roundtrip_status": {layer: value["status"] for layer, value in roundtrip.items()},
    }
    write_json(report_dir / "summary.json", summary)
    model_readme = f"""# iHX308 v0.3 omics-integrated candidate

This three-layer bundle is derived from the reviewed v0.2 release and integrates
the owner-scoped wild-type 48 h metabolomics and short-read transcriptomics.

- Build status: `{build_status}`
- Metabolite identity changes: {len(decisions)} reviewed KEGG annotations on
  existing entities only
- Transcriptomics: `{transcriptomics_status}`
- Network policy: no metabolite, reaction, bound, GPR, compartment, or objective
  change from v0.2

The simulation-ready layer is the primary functional and MEMOTE comparison
target. Exact RNA and metabolite abundance tables remain restricted under
`data/processed/`; tracked reports contain aggregate QA and provenance only.
The future long-read transcriptome is an independent gene-structure refinement
input and must not overwrite this frozen short-read/metabolomics evidence.
"""
    (model_dir / "README.md").write_text(model_readme, encoding="utf-8")
    qa_readme = f"""# HX-308 v0.3 model QA

This directory binds the v0.3 omics-integrated model build to identity
decisions, SBML round-trip checks, metabolic tasks, the operational energy-cycle
screen, and model-hash-bound MEMOTE snapshots.

Current build status: `{build_status}`. Expression is linked as soft condition
evidence only and is not converted into flux or thermodynamic constraints.
"""
    (report_dir / "README.md").write_text(qa_readme, encoding="utf-8")
    manifest = {
        **summary,
        "freeze_date": FREEZE_DATE,
        "environment": {
            "python": platform.python_version(),
            "cobra": cobra.__version__,
            "libsbml": importlib.metadata.version("python-libsbml"),
            "scipy": importlib.metadata.version("scipy"),
            "cuda_required": False,
        },
        "inputs": {
            decision_path.relative_to(root).as_posix(): sha256_file(decision_path),
            omics_path.relative_to(root).as_posix(): sha256_file(omics_path),
            **{
                (source_dir / filename).relative_to(root).as_posix(): source_hashes[layer]
                for layer, filename in SOURCE_LAYER_FILES.items()
            },
            **(
                {expression_summary_path.relative_to(root).as_posix(): sha256_file(expression_summary_path)}
                if expression_summary is not None else {}
            ),
        },
        "counts": {
            layer: {
                "reactions": len(model.reactions),
                "metabolites": len(model.metabolites),
                "genes": len(model.genes),
            }
            for layer, model in models.items()
        },
        "canonical_derived_relationships": {
            layer: {
                "canonical_xml": filename,
                "derived_json": filename.removesuffix(".xml") + ".json",
                "derived_mat": filename.removesuffix(".xml") + ".mat",
            }
            for layer, filename in LAYER_FILES.items()
        },
        "artifacts": _artifact_manifest(model_dir, exclude={"manifest.json"}),
        "qa_artifacts": _artifact_manifest(report_dir),
    }
    write_json(model_dir / "manifest.json", manifest)
    return manifest
