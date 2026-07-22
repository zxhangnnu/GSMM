#!/usr/bin/env python3
"""Run the verified TurNuP model on prepared HX-308 reaction inputs."""

from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import pandas as pd


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def file_sha256(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--turnup-repo", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--run-metadata", required=True)
    args = parser.parse_args()

    input_path = Path(args.input).resolve()
    repo = Path(args.turnup_repo).resolve()
    code_dir = repo / "code"
    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    if not (code_dir / "kcat_prediction.py").is_file():
        raise FileNotFoundError(f"TurNuP inference code not found in {code_dir}")
    rows = read_rows(input_path)
    if not rows:
        raise RuntimeError("TurNuP input is empty")

    previous_cwd = Path.cwd()
    os.chdir(code_dir)
    sys.path.insert(0, str(code_dir))
    try:
        from kcat_prediction import kcat_predicton  # noqa: E402

        prediction = kcat_predicton(
            [row["substrates"] for row in rows],
            [row["products"] for row in rows],
            [row["sequence"] for row in rows],
        )
    finally:
        os.chdir(previous_cwd)

    if len(prediction) != len(rows):
        raise RuntimeError(
            f"TurNuP returned {len(prediction)} rows for {len(rows)} inputs"
        )
    metadata_columns = [column for column in rows[0] if column != "sequence"]
    metadata = pd.DataFrame(
        [{column: row[column] for column in metadata_columns} for row in rows]
    )
    prediction_output = prediction[["complete", "kcat [s^(-1)]"]].reset_index(
        drop=True
    )
    output_frame = pd.concat([metadata, prediction_output], axis=1)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_frame.to_csv(output_path, sep="\t", index=False)
    asset_paths = [
        repo / "data/saved_models/ESM1b/esm1b_t33_650M_UR50S.pt",
        repo / "data/saved_models/ESM1b/esm1b_t33_650M_UR50S-contact-regression.pt",
        repo / "data/saved_models/ESM1b/model_ESM_binary_A100_epoch_1_new_split.pkl",
        repo / "data/saved_models/xgboost/xgboost_train_and_test.pkl",
    ]
    if not all(path.is_file() for path in asset_paths):
        missing = [str(path) for path in asset_paths if not path.is_file()]
        raise FileNotFoundError(f"Missing TurNuP model assets: {missing}")
    run_metadata = {
        "schema_version": "hx308-turnup-run-2",
        "input": {
            "path": str(input_path),
            "bytes": input_path.stat().st_size,
            "sha256": file_sha256(input_path),
        },
        "turnup_repo": str(repo),
        "output": {
            "path": str(output_path.resolve()),
            "bytes": output_path.stat().st_size,
            "sha256": file_sha256(output_path),
        },
        "rows": len(rows),
        "complete_rows": int(prediction["complete"].sum()),
        "protein_length_limit_aa": 1022,
        "sequences_above_model_limit": sum(
            len(row["sequence"]) > 1022 for row in rows
        ),
        "model_assets": [
            {
                "path": str(path.resolve()),
                "bytes": path.stat().st_size,
                "sha256": file_sha256(path),
            }
            for path in asset_paths
        ],
    }
    metadata_path = Path(args.run_metadata)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(run_metadata, indent=2) + "\n", encoding="utf-8")
    print(output_path.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
