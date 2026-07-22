#!/usr/bin/env python3
"""Compare explicit-Cobra and published-geckopy protein supply semantics."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path

import geckopy


ROOT = Path(__file__).resolve().parents[1]


def file_sha256(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model",
        default=ROOT
        / "models/hx308/ecgsmm/v0.4-provisional/eciHX308-v0.4-provisional.xml",
    )
    parser.add_argument(
        "--output",
        default=ROOT
        / "reports/hx308-ecgsmm-v04-provisional/geckopy_compatibility.json",
    )
    parser.add_argument("--expected-canonical-objective", type=float, required=True)
    parser.add_argument("--expected-protein-count", type=int, required=True)
    args = parser.parse_args()

    model_path = Path(args.model)
    try:
        recorded_model_path = str(model_path.resolve().relative_to(ROOT))
    except ValueError:
        recorded_model_path = str(model_path.resolve())
    model = geckopy.io.read_sbml_ec_model(
        str(model_path), hardcoded_rev_reactions=False
    )
    unaligned_flux, unaligned_protein = model.optimize()

    # Proteins identified through the SBML Protein group are assigned native
    # geckopy pseudo-exchange variables with a default upper bound of 1000.
    # The canonical explicit model already supplies them through draw_prot_*
    # reactions, so disable only those additional native sources for a semantic
    # comparison. The SBML and production model are not modified.
    for protein in model.proteins:
        protein.upper_bound = 0.0
    aligned_flux, aligned_protein = model.optimize()

    tolerance = 1e-7
    report = {
        "schema_version": "hx308-geckopy-compatibility-1",
        "published_geckopy_version": getattr(geckopy, "__version__", "0.0.1"),
        "model": {"path": recorded_model_path, "sha256": file_sha256(model_path)},
        "counts": {
            "reactions": len(model.reactions),
            "metabolites_excluding_proteins": len(model.metabolites),
            "genes": len(model.genes),
            "proteins": len(model.proteins),
        },
        "unaligned_native_protein_sources": {
            "flux_status": unaligned_flux.status,
            "protein_status": unaligned_protein.status,
            "objective": float(unaligned_flux.objective_value),
            "interpretation": "not comparable; native protein sources bypass explicit draw reactions",
        },
        "aligned_explicit_draw_semantics": {
            "flux_status": aligned_flux.status,
            "protein_status": aligned_protein.status,
            "objective": float(aligned_flux.objective_value),
            "expected_canonical_objective": args.expected_canonical_objective,
            "absolute_difference": abs(
                float(aligned_flux.objective_value)
                - args.expected_canonical_objective
            ),
        },
    }
    report["status"] = (
        "PASS"
        if report["counts"]["proteins"] == args.expected_protein_count
        and aligned_flux.status == "optimal"
        and aligned_protein.status == "optimal"
        and report["aligned_explicit_draw_semantics"]["absolute_difference"]
        <= tolerance
        else "FAIL"
    )
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(report["status"])
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
