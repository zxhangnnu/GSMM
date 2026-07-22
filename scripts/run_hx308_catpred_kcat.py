#!/usr/bin/env python3
"""Run the verified CatPred kcat ensemble on prepared HX-308 inputs."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys


def checkpoint_inventory(checkpoint_dir: Path) -> list[dict[str, object]]:
    checkpoints = sorted(checkpoint_dir.glob("model_*/model.pt"))
    if len(checkpoints) != 10:
        raise RuntimeError(
            f"Expected 10 CatPred ensemble checkpoints, found {len(checkpoints)} in "
            f"{checkpoint_dir}"
        )
    inventory = []
    for index, path in enumerate(checkpoints):
        if path.parent.name != f"model_{index}" or path.stat().st_size <= 0:
            raise RuntimeError(f"Unexpected CatPred checkpoint layout: {path}")
        inventory.append(
            {
                "path": str(path.resolve()),
                "bytes": path.stat().st_size,
                "sha256": file_sha256(path),
            }
        )
    return inventory


def file_sha256(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--catpred-repo", required=True)
    parser.add_argument("--checkpoint-dir", required=True)
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--run-metadata", required=True)
    parser.add_argument("--esm2-checkpoint", required=True)
    parser.add_argument("--cpu", action="store_true")
    parser.add_argument(
        "--trusted-verified-checkpoints",
        action="store_true",
        help="Required acknowledgement for the recorded official legacy checkpoints.",
    )
    args = parser.parse_args()

    if not args.trusted_verified_checkpoints:
        raise RuntimeError(
            "Refusing legacy checkpoint deserialization without "
            "--trusted-verified-checkpoints"
        )
    input_path = Path(args.input).resolve()
    repo = Path(args.catpred_repo).resolve()
    checkpoint_dir = Path(args.checkpoint_dir).resolve()
    esm2_checkpoint = Path(args.esm2_checkpoint).resolve()
    results_dir = Path(args.results_dir).resolve()
    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    if not (repo / "catpred" / "inference" / "service.py").is_file():
        raise FileNotFoundError(f"CatPred inference package not found in {repo}")
    if not esm2_checkpoint.is_file():
        raise FileNotFoundError(esm2_checkpoint)
    inventory = checkpoint_inventory(checkpoint_dir)
    regression_checkpoint = esm2_checkpoint.with_name(
        f"{esm2_checkpoint.stem}-contact-regression.pt"
    )
    if not regression_checkpoint.is_file():
        raise FileNotFoundError(regression_checkpoint)

    sys.path.insert(0, str(repo))
    os.environ["CATPRED_ALLOW_UNSAFE_DESERIALIZATION"] = "1"
    from catpred.inference import (  # noqa: E402
        PredictionRequest,
        run_inprocess_prediction_pipeline,
    )

    request = PredictionRequest(
        parameter="kcat",
        input_file=str(input_path),
        checkpoint_dir=str(checkpoint_dir),
        use_gpu=not args.cpu,
        repo_root=str(repo),
        python_executable=sys.executable,
    )
    output = Path(
        run_inprocess_prediction_pipeline(request, results_dir=str(results_dir))
    ).resolve()
    metadata = {
        "schema_version": "hx308-catpred-run-2",
        "input": {
            "path": str(input_path),
            "bytes": input_path.stat().st_size,
            "sha256": file_sha256(input_path),
        },
        "catpred_repo": str(repo),
        "checkpoint_dir": str(checkpoint_dir),
        "checkpoint_inventory": inventory,
        "esm2_checkpoint": {
            "path": str(esm2_checkpoint),
            "bytes": esm2_checkpoint.stat().st_size,
            "sha256": file_sha256(esm2_checkpoint),
        },
        "esm2_contact_regression": {
            "path": str(regression_checkpoint),
            "bytes": regression_checkpoint.stat().st_size,
            "sha256": file_sha256(regression_checkpoint),
        },
        "device_request": "cpu" if args.cpu else "cuda",
        "output": {
            "path": str(output),
            "bytes": output.stat().st_size,
            "sha256": file_sha256(output),
        },
        "rows": sum(1 for _ in input_path.open(encoding="utf-8")) - 1,
    }
    metadata_path = Path(args.run_metadata)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
