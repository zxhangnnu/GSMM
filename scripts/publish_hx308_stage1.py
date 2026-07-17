#!/usr/bin/env python3
"""Publish the generated HX-308 Stage 1 model bundle with frozen hashes."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


SOURCE_DIRECTORY = ROOT / "data/processed/hx308/model/stage1_multireference_union"
SUMMARY_PATH = SOURCE_DIRECTORY / "full_reconstruction_summary.json"
DEFAULT_OUTPUT = ROOT / "models/hx308/stage1"

ARTIFACTS = {
    "simulation_ready": (
        SOURCE_DIRECTORY / "iHX308_GEM_v0_1_simulation_ready_draft.xml",
        "iHX308-GEM-v0.1.xml",
    ),
    "full_reconstruction": (
        SOURCE_DIRECTORY / "iHX308_GEM_v0_1_full_reconstruction_draft.xml",
        "iHX308-GENRE-v0.1-full-reconstruction.xml",
    ),
    "high_confidence_subset": (
        SOURCE_DIRECTORY / "iHX308_GEM_v0_1_high_confidence_curated_subset.xml",
        "iHX308-GEM-v0.1-high-confidence-subset.xml",
    ),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_copy(source: Path, destination: Path) -> None:
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    shutil.copy2(source, temporary)
    temporary.replace(destination)


def model_content_fingerprint(model: object) -> str:
    """Hash biological model content while excluding model ID and display name."""
    payload = {
        "compartments": dict(sorted(model.compartments.items())),
        "metabolites": [
            {
                "id": metabolite.id, "name": metabolite.name, "formula": metabolite.formula,
                "charge": metabolite.charge, "compartment": metabolite.compartment,
                "annotation": metabolite.annotation,
            }
            for metabolite in sorted(model.metabolites, key=lambda item: item.id)
        ],
        "reactions": [
            {
                "id": reaction.id, "name": reaction.name, "bounds": reaction.bounds,
                "gpr": reaction.gene_reaction_rule,
                "stoichiometry": sorted((metabolite.id, coefficient) for metabolite, coefficient in reaction.metabolites.items()),
                "annotation": reaction.annotation,
            }
            for reaction in sorted(model.reactions, key=lambda item: item.id)
        ],
        "genes": [
            {"id": gene.id, "name": gene.name, "annotation": gene.annotation}
            for gene in sorted(model.genes, key=lambda item: item.id)
        ],
    }
    encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"), default=str).encode()
    return hashlib.sha256(encoded).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-directory", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--memote-metadata",
        type=Path,
        default=ROOT / "reports/hx308-stage1-qa/final-memote/run_metadata.json",
    )
    args = parser.parse_args()

    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    output = args.output_directory.resolve()
    output.mkdir(parents=True, exist_ok=True)

    artifact_manifest: dict[str, dict[str, object]] = {}
    for role, (source, filename) in ARTIFACTS.items():
        if not source.exists():
            raise FileNotFoundError(source)
        destination = output / filename
        atomic_copy(source, destination)
        artifact_manifest[role] = {
            "path": destination.name,
            "sha256": sha256(destination),
            "bytes": destination.stat().st_size,
            "generated_source": source.relative_to(ROOT).as_posix(),
        }

    # JSON is a convenient Python/R interchange form of the primary simulation model.
    from cobra.io import read_sbml_model, save_json_model

    primary = output / ARTIFACTS["simulation_ready"][1]
    primary_json = output / "iHX308-GEM-v0.1.json"
    model = read_sbml_model(str(primary))
    full_model = read_sbml_model(str(output / ARTIFACTS["full_reconstruction"][1]))
    simulation_fingerprint = model_content_fingerprint(model)
    full_fingerprint = model_content_fingerprint(full_model)
    if simulation_fingerprint != full_fingerprint:
        raise ValueError("Frozen full-reconstruction and simulation-ready aliases diverge unexpectedly")
    save_json_model(model, str(primary_json), pretty=False)
    artifact_manifest["simulation_ready_json"] = {
        "path": primary_json.name,
        "sha256": sha256(primary_json),
        "bytes": primary_json.stat().st_size,
        "generated_source": artifact_manifest["simulation_ready"]["path"],
    }

    memote = None
    if args.memote_metadata.exists():
        memote = json.loads(args.memote_metadata.read_text(encoding="utf-8"))
        expected_hash = artifact_manifest["simulation_ready"]["sha256"]
        if memote["model_sha256"] != expected_hash:
            raise ValueError(
                "MEMOTE metadata does not match the published simulation model: "
                f"{memote['model_sha256']} != {expected_hash}"
            )

    manifest = {
        "model_version": "iHX308-GEM-v0.1-stage1",
        "status": "comprehensive_stage1_draft_not_release_accepted",
        "primary_artifact": artifact_manifest["simulation_ready"]["path"],
        "artifact_relationship": {
            "artifact_files": 3,
            "sbml_content_states": 2,
            "comprehensive_aliases": [
                artifact_manifest["simulation_ready"]["path"],
                artifact_manifest["full_reconstruction"]["path"],
            ],
            "relationship": "identical biological content at this freeze; distinct role and model ID/name only",
            "comprehensive_content_fingerprint_sha256": simulation_fingerprint,
            "high_confidence_subset_is_distinct": True,
            "candidate_only_knowledge_location": "reports/hx308-stage1-union/full_reconstruction_ledger.tsv",
        },
        "counts": summary["counts"],
        "enzyme_catalog": summary["enzyme_catalog"],
        "template_gene_reconciliation": summary["template_gene_reconciliation"],
        "metabolic_task_gate": summary["metabolic_task_gate"],
        "sbml_roundtrip": summary["sbml_roundtrip"],
        "memote": memote,
        "artifacts": artifact_manifest,
        "build_summary": SUMMARY_PATH.relative_to(ROOT).as_posix(),
    }
    (output / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    (output / "README.md").write_text(
        "# iHX308-GEM v0.1 Stage 1\n\n"
        "This directory contains three files for distinct delivery roles but only two biological content states. "
        "`iHX308-GEM-v0.1.xml` is the primary comprehensive simulation-ready model. "
        "`iHX308-GENRE-v0.1-full-reconstruction.xml` is its high-recall knowledgebase alias; at this freeze it has identical stoichiometry, bounds, GPRs and annotations and differs only in model ID/name. Candidate-only knowledge is retained in the external ledgers rather than as unsafe formal SBML GPRs. "
        "`iHX308-GEM-v0.1-high-confidence-subset.xml` is the distinct conservative curated content state.\n\n"
        "The two comprehensive XML artifacts exceed 10 MiB and are stored through Git LFS. Install Git LFS before cloning or checking out this bundle. Hashes and byte counts in `manifest.json` describe the materialized SBML files, not their small Git LFS pointer blobs.\n\n"
        "This is not a release-accepted biological model: HX-specific biomass composition, "
        "several net lipid/degradation tasks, mitochondrial-genome recovery, and remaining "
        "reaction/GPR repair rows still require Stage 1 curation. See `manifest.json` and "
        "`reports/hx308-stage1-union/` for exact hashes, counts, evidence and limitations.\n",
        encoding="utf-8",
    )
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
