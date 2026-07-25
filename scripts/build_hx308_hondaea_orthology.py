#!/usr/bin/env python3
"""Build a reciprocal-proteome evidence layer and annotate iHX308 safely."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cobra.io import read_sbml_model, write_sbml_model  # noqa: E402
from cobra.util.solver import linear_reaction_coefficients  # noqa: E402

from gsmm.annotation.hondaea_orthology import (  # noqa: E402
    DIAMOND_FIELDS,
    accepted_reference_rows,
    classify_hx308_to_hondaea,
    read_diamond_hits,
    read_fasta_sequences,
    read_uniprot_annotations,
)


EXPECTED_MODEL_SHA256 = (
    "875b3bfde717c33f7b80c60ada651455620c2469dfba9465cac353974c9b72b2"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def project_path(path: Path) -> str:
    return path.resolve().relative_to(ROOT.resolve()).as_posix()


def require_sha256(path: Path, expected: str, label: str) -> None:
    observed = sha256(path)
    if observed != expected:
        raise ValueError(
            f"{label} SHA-256 mismatch: expected {expected}, observed {observed}"
        )


def load_bound_memote_summary(
    output_model_sha256: str,
    metadata_path: Path,
    scorecard_path: Path,
) -> dict[str, object] | None:
    """Load MEMOTE only when both files exist and bind to the exact model."""
    if metadata_path.exists() != scorecard_path.exists():
        raise ValueError("Incomplete MEMOTE snapshot: metadata/scorecard pair required")
    if not metadata_path.exists():
        return None
    memote = json.loads(metadata_path.read_text(encoding="utf-8"))
    if memote["model_sha256"] != output_model_sha256:
        raise ValueError(
            "MEMOTE snapshot is stale: run_metadata model SHA-256 "
            f"{memote['model_sha256']} != output model {output_model_sha256}"
        )
    sections: dict[str, float] = {}
    with scorecard_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["scope"] == "section":
                sections[row["identifier"]] = float(row["metric"])
    return {
        "version": memote["versions"]["memote"],
        "model_sha256": memote["model_sha256"],
        "total_score": memote["memote_total_score"],
        "sections": sections,
        "delta_vs_v0.3new": (
            memote["memote_total_score"] - 0.9138272057906794
        ),
        "interpretation": (
            "The homolog-only namespace is scientifically useful provenance "
            "but is intentionally not scored as an HX-308 UniProt, NCBI "
            "Protein, RefSeq, or KEGG Genes accession."
        ),
    }


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def run_search(
    diamond: Path,
    hx_fasta: Path,
    hondaea_fasta: Path,
    output_dir: Path,
    threads: int,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    hondaea_db = output_dir / "hondaea"
    hx_db = output_dir / "hx308"
    commands = [
        [str(diamond), "makedb", "--in", str(hondaea_fasta), "--db", str(hondaea_db)],
        [str(diamond), "makedb", "--in", str(hx_fasta), "--db", str(hx_db)],
        [
            str(diamond), "blastp", "--query", str(hx_fasta), "--db", str(hondaea_db),
            "--out", str(output_dir / "hx308_to_hondaea.tsv"),
            "--very-sensitive", "--max-target-seqs", "25", "--evalue", "1e-5",
            "--threads", str(threads), "--outfmt", "6", *DIAMOND_FIELDS,
        ],
        [
            str(diamond), "blastp", "--query", str(hondaea_fasta), "--db", str(hx_db),
            "--out", str(output_dir / "hondaea_to_hx308.tsv"),
            "--very-sensitive", "--max-target-seqs", "25", "--evalue", "1e-5",
            "--threads", str(threads), "--outfmt", "6", *DIAMOND_FIELDS,
        ],
    ]
    for command in commands:
        subprocess.run(command, check=True)


def reaction_state(model: Any) -> dict[str, tuple[float, float, str, tuple[tuple[str, float], ...]]]:
    return {
        reaction.id: (
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            reaction.gene_reaction_rule,
            tuple(sorted(
                (metabolite.id, float(coefficient))
                for metabolite, coefficient in reaction.metabolites.items()
            )),
        )
        for reaction in model.reactions
    }


def objective_state(model: Any) -> dict[str, float]:
    return {
        reaction.id: float(coefficient)
        for reaction, coefficient in linear_reaction_coefficients(model).items()
    }


def annotate_model(model: Any, accepted: dict[str, dict[str, object]]) -> int:
    annotated = 0
    for gene in model.genes:
        row = accepted.get(gene.id)
        if row is None:
            continue
        gene.annotation["hx308.hondaea_reference_proteome"] = "UP000241890"
        gene.annotation["hx308.hondaea_reference_taxonomy"] = "2315210"
        gene.annotation["hx308.hondaea_uniprot_homolog"] = str(
            row["hondaea_uniprot_accession"]
        )
        if row["hondaea_orf_id"]:
            gene.annotation["hx308.hondaea_orf_homolog"] = str(row["hondaea_orf_id"])
        gene.annotation["hx308.hondaea_rbh_class"] = str(row["evidence_class"])
        gene.annotation["hx308.hondaea_identity_pct"] = str(row["pident"])
        gene.annotation["hx308.hondaea_query_coverage_pct"] = str(
            row["hx308_coverage_pct"]
        )
        gene.annotation["hx308.hondaea_reference_coverage_pct"] = str(
            row["hondaea_coverage_pct"]
        )
        gene.annotation["hx308.hondaea_accession_semantics"] = (
            "reference_homolog_only_not_HX308_accession"
        )
        annotated += 1
    return annotated


def main() -> None:
    parser = argparse.ArgumentParser()
    source = (
        ROOT / "data/external/hx308/hondaea-fermentalgiana/"
        "UP000241890/2026-07-25"
    )
    parser.add_argument(
        "--hx-fasta", type=Path,
        default=(
            ROOT / "data/processed/hx308/orthology/"
            "orthofinder3.1.5_hx308_aurli1/input_proteomes/HX308.faa"
        ),
    )
    parser.add_argument(
        "--hondaea-fasta", type=Path, default=source / "UP000241890.fasta"
    )
    parser.add_argument(
        "--hondaea-annotations", type=Path,
        default=source / "UP000241890.annotations.tsv",
    )
    parser.add_argument(
        "--input-model", type=Path,
        default=(
            ROOT / "data/processed/hx308/v0.3new-monotonic/"
            "iHX308-GEM-v0.3new-simulation-qualified.xml"
        ),
    )
    parser.add_argument(
        "--source-manifest", type=Path,
        default=ROOT / "reports/hx308-hondaea-orthology/source_manifest.json",
    )
    parser.add_argument(
        "--output-dir", type=Path,
        default=ROOT / "data/processed/hx308/hondaea-orthology-v0.1",
    )
    parser.add_argument(
        "--report-dir", type=Path,
        default=ROOT / "reports/hx308-hondaea-orthology",
    )
    parser.add_argument(
        "--diamond", type=Path,
        default=ROOT / "data/external/hx308/software/diamond-2.2.4/diamond",
    )
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--run-search", action="store_true")
    parser.add_argument("--near-best-ratio", type=float, default=0.95)
    args = parser.parse_args()

    frozen_source = json.loads(args.source_manifest.read_text(encoding="utf-8"))
    require_sha256(
        args.hx_fasta, frozen_source["hx308_fasta"]["sha256"], "HX-308 FASTA"
    )
    require_sha256(
        args.hondaea_fasta, frozen_source["fasta"]["sha256"], "Hondaea FASTA"
    )
    require_sha256(
        args.hondaea_annotations,
        frozen_source["annotations"]["sha256"],
        "Hondaea annotation table",
    )
    if (
        frozen_source["uniprot_release"] != "2026_02"
        or frozen_source["uniprot_release_date"] != "2026-06-10"
    ):
        raise ValueError("Unexpected frozen UniProt release metadata")

    diamond_dir = args.output_dir / "diamond"
    if args.run_search:
        run_search(
            args.diamond, args.hx_fasta, args.hondaea_fasta,
            diamond_dir, args.threads,
        )
    forward_path = diamond_dir / "hx308_to_hondaea.tsv"
    reverse_path = diamond_dir / "hondaea_to_hx308.tsv"
    if not forward_path.exists() or not reverse_path.exists():
        raise FileNotFoundError("Reciprocal DIAMOND outputs are missing")

    hx_sequences = read_fasta_sequences(args.hx_fasta)
    hondaea_sequences = read_fasta_sequences(
        args.hondaea_fasta, normalize_uniprot=True
    )
    annotations = read_uniprot_annotations(args.hondaea_annotations)
    forward = read_diamond_hits(forward_path, normalize_subject_uniprot=True)
    reverse = read_diamond_hits(reverse_path, normalize_query_uniprot=True)
    rows = classify_hx308_to_hondaea(
        hx_sequences,
        hondaea_sequences,
        forward,
        reverse,
        annotations,
        near_best_ratio=args.near_best_ratio,
    )
    write_tsv(args.output_dir / "hx308_to_hondaea_evidence.tsv", rows)

    if sha256(args.input_model) != EXPECTED_MODEL_SHA256:
        raise ValueError("Input v0.3new SHA-256 does not match the frozen model")
    model = read_sbml_model(str(args.input_model))
    original_gene_annotations = {
        gene.id: dict(gene.annotation) for gene in model.genes
    }
    before_reactions = reaction_state(model)
    before_objective = objective_state(model)
    before_ids = {
        "reactions": {reaction.id for reaction in model.reactions},
        "metabolites": {metabolite.id for metabolite in model.metabolites},
        "genes": {gene.id for gene in model.genes},
    }
    accepted = accepted_reference_rows(rows)
    annotated_gene_count = annotate_model(model, accepted)
    model.id = "iHX308_GEM_v0_4new_hondaea_evidence"
    model.name = "iHX308 GEM v0.4new with Hondaea FCC1311 orthology evidence"

    output_model = (
        args.output_dir / "iHX308-GEM-v0.4new-hondaea-evidence.xml"
    )
    write_sbml_model(model, str(output_model))
    output_model_sha256 = sha256(output_model)
    roundtrip = read_sbml_model(str(output_model))
    after_ids = {
        "reactions": {reaction.id for reaction in roundtrip.reactions},
        "metabolites": {metabolite.id for metabolite in roundtrip.metabolites},
        "genes": {gene.id for gene in roundtrip.genes},
    }
    invariants = {
        "entity_id_sets_identical": before_ids == after_ids,
        "reaction_stoichiometry_bounds_and_gprs_identical": (
            before_reactions == reaction_state(roundtrip)
        ),
        "objective_identical": before_objective == objective_state(roundtrip),
        "standard_uniprot_accessions_added": sum(
            "uniprot" in gene.annotation
            and "uniprot" not in original_gene_annotations[gene.id]
            for gene in roundtrip.genes
        ),
    }
    if not all((
        invariants["entity_id_sets_identical"],
        invariants["reaction_stoichiometry_bounds_and_gprs_identical"],
        invariants["objective_identical"],
    )) or invariants["standard_uniprot_accessions_added"]:
        raise AssertionError(f"Model identity guard failed: {invariants}")

    classes = Counter(str(row["evidence_class"]) for row in rows)
    model_gene_ids = before_ids["genes"]
    model_rows = [row for row in rows if row["hx308_gene_id"] in model_gene_ids]
    model_classes = Counter(str(row["evidence_class"]) for row in model_rows)
    model_accepted = sum(
        str(row["evidence_class"]).endswith("_rbh") for row in model_rows
    )
    model_exact = model_classes["full_length_sequence_identical_rbh"]
    summary = {
        "status": "BUILT_V04NEW_HONDAEA_EVIDENCE",
        "version": "v0.4new-hondaea-evidence",
        "interpretation": (
            "FCC1311 accessions are near-species homolog evidence only and are "
            "not asserted as HX-308 public accessions."
        ),
        "sources": {
            "hx308_fasta": {
                "path": project_path(args.hx_fasta),
                "sha256": sha256(args.hx_fasta),
                "proteins": len(hx_sequences),
            },
            "hondaea_fasta": {
                "path": project_path(args.hondaea_fasta),
                "sha256": sha256(args.hondaea_fasta),
                "proteins": len(hondaea_sequences),
                "uniprot_proteome": "UP000241890",
                "ncbi_taxonomy_id": 2315210,
                "wgs_accession": "BEYU01",
                "retrieval_date": frozen_source["retrieval_date"],
                "uniprot_release": frozen_source["uniprot_release"],
                "uniprot_release_date": frozen_source["uniprot_release_date"],
                "url": (
                    "https://rest.uniprot.org/uniprotkb/stream?"
                    "format=fasta&query=%28proteome%3AUP000241890%29"
                ),
                "license": (
                    "UniProt database copyrightable elements: CC BY 4.0"
                ),
                "license_url": "https://www.uniprot.org/help/license",
            },
            "hondaea_annotations": {
                "path": project_path(args.hondaea_annotations),
                "sha256": sha256(args.hondaea_annotations),
                "url": (
                    "https://rest.uniprot.org/uniprotkb/stream?"
                    "format=tsv&fields=accession%2Cid%2Cprotein_name%2Cgene_names"
                    "%2Corganism_id%2Clength%2Cxref_refseq%2Cxref_embl%2Cec"
                    "%2Cgo_id&query=%28proteome%3AUP000241890%29"
                ),
            },
        },
        "whole_proteome": {
            "hx308_proteins": len(hx_sequences),
            "hondaea_proteins": len(hondaea_sequences),
            "classification_counts": dict(sorted(classes.items())),
            "hx308_queries_with_any_hit": len(hx_sequences) - classes["no_hit"],
            "full_length_sequence_identical_pairs": sum(
                row["full_length_sequence_identical"] == "true" for row in rows
            ),
        },
        "model_gene_layer": {
            "total_model_genes": len(model_gene_ids),
            "classification_counts": dict(sorted(model_classes.items())),
            "unique_rbh_evidence_genes": model_accepted,
            "full_length_sequence_identical_reference_genes": model_exact,
            "full_length_sequence_identical_pairs": sum(
                row["full_length_sequence_identical"] == "true"
                for row in model_rows
            ),
            "genes_annotated_with_homolog_only_evidence": annotated_gene_count,
            "standard_HX308_accessions_created": 0,
        },
        "model": {
            "input_path": project_path(args.input_model),
            "input_sha256": EXPECTED_MODEL_SHA256,
            "output_path": project_path(output_model),
            "output_sha256": output_model_sha256,
            "reactions": len(roundtrip.reactions),
            "metabolites": len(roundtrip.metabolites),
            "genes": len(roundtrip.genes),
            "gpr_reactions": sum(bool(reaction.gene_reaction_rule) for reaction in roundtrip.reactions),
            "invariants": invariants,
        },
        "gpr_policy": {
            "new_reactions": 0,
            "new_genes": 0,
            "changed_gprs": 0,
            "reason": (
                "Sequence similarity alone supports gene provenance but does not "
                "establish reaction chemistry, compartment, direction, complex "
                "stoichiometry, or isoenzyme Boolean logic."
            ),
        },
    }
    memote_metadata = args.output_dir / "memote" / "run_metadata.json"
    memote_scorecard = args.output_dir / "memote" / "memote_scorecard.tsv"
    memote_summary = load_bound_memote_summary(
        output_model_sha256, memote_metadata, memote_scorecard
    )
    if memote_summary is not None:
        summary["memote"] = memote_summary
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    (args.output_dir / "manifest.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary["model_gene_layer"], ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
