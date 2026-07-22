#!/usr/bin/env python3
"""Prepare external CatPred and TurNuP inputs for unresolved HX-308 kcat rows."""

from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cobra.io import read_sbml_model  # noqa: E402
from gsmm.enzyme.prediction import (  # noqa: E402
    load_sequences,
    prepare_prediction_inputs,
    read_tsv,
)


def write_rows(path: Path, rows: list[dict[str, object]], *, delimiter: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter=delimiter,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def file_record(path: Path) -> dict[str, object]:
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {
        "path": str(path.resolve()),
        "bytes": path.stat().st_size,
        "sha256": digest.hexdigest(),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model",
        default=ROOT / "models/hx308/stage1/v0.2/iHX308-GEM-v0.2-simulation-ready.xml",
    )
    parser.add_argument(
        "--parameters",
        default=ROOT / "reports/hx308-ecgsmm-v04-provisional/kcat_selected.tsv",
    )
    parser.add_argument("--protein-fasta", required=True)
    parser.add_argument("--turnup-mol-dir")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--preparation-metadata")
    args = parser.parse_args()

    turnup_kegg_ids = None
    if args.turnup_mol_dir:
        mol_dir = Path(args.turnup_mol_dir)
        turnup_kegg_ids = frozenset(path.stem for path in mol_dir.glob("*.mol"))
        if not turnup_kegg_ids:
            raise RuntimeError(f"No packaged TurNuP mol files found in {mol_dir}")
    catpred, turnup, applicability = prepare_prediction_inputs(
        read_sbml_model(str(args.model)),
        read_tsv(args.parameters),
        load_sequences(args.protein_fasta),
        turnup_kegg_ids,
    )
    output = Path(args.output_dir)
    write_rows(output / "catpred_input.csv", catpred, delimiter=",")
    write_rows(output / "turnup_input.tsv", turnup, delimiter="\t")
    write_rows(output / "prediction_applicability.tsv", applicability, delimiter="\t")
    metadata_path = (
        Path(args.preparation_metadata)
        if args.preparation_metadata
        else output / "preparation_manifest.json"
    )
    metadata = {
        "schema_version": "hx308-kcat-prediction-preparation-1",
        "inputs": {
            "model": file_record(Path(args.model)),
            "parameters": file_record(Path(args.parameters)),
            "protein_fasta": file_record(Path(args.protein_fasta)),
            "turnup_packaged_mol_ids": {
                "directory": str(Path(args.turnup_mol_dir).resolve())
                if args.turnup_mol_dir
                else None,
                "count": len(turnup_kegg_ids or ()),
                "sorted_id_set_sha256": sha256(
                    "\n".join(sorted(turnup_kegg_ids or ())).encode("utf-8")
                ).hexdigest(),
            },
        },
        "outputs": {
            "catpred_input": file_record(output / "catpred_input.csv"),
            "turnup_input": file_record(output / "turnup_input.tsv"),
            "prediction_applicability": file_record(
                output / "prediction_applicability.tsv"
            ),
        },
        "counts": {
            "catpred_ready": len(catpred),
            "turnup_ready": len(turnup),
            "audited_default_rows": len(applicability),
        },
    }
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"CatPred ready: {len(catpred)}")
    print(f"TurNuP ready: {len(turnup)}")
    print(f"Audited default rows: {len(applicability)}")
    print(f"Preparation manifest: {metadata_path.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
