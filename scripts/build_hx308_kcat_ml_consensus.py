#!/usr/bin/env python3
"""Create a sequence-free, auditable HX-308 ML kcat consensus bundle."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.enzyme.consensus import build_ml_consensus  # noqa: E402


def read_rows(path: Path, delimiter: str) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        if not rows:
            return
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def file_sha256(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_record(path: Path, *, portable: bool = False) -> dict[str, object]:
    resolved = path.resolve()
    recorded_path = str(resolved)
    if portable:
        try:
            recorded_path = str(resolved.relative_to(ROOT))
        except ValueError:
            pass
    return {
        "path": recorded_path,
        "bytes": path.stat().st_size,
        "sha256": file_sha256(path),
    }


def verified_receipt(path: Path) -> dict[str, object]:
    receipt = json.loads(path.read_text(encoding="utf-8"))
    for key in ("input", "output"):
        record = receipt.get(key)
        if not isinstance(record, dict) or not record.get("sha256"):
            raise ValueError(f"Receipt {path} lacks hashed {key} record")
        payload = Path(str(record["path"]))
        if not payload.is_file() or file_sha256(payload) != record["sha256"]:
            raise ValueError(f"Receipt {path} does not match {key} payload")
    return receipt


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--applicability", required=True)
    parser.add_argument("--catpred", required=True)
    parser.add_argument("--turnup", required=True)
    parser.add_argument("--preparation-metadata", required=True)
    parser.add_argument("--catpred-run-metadata", required=True)
    parser.add_argument("--turnup-run-metadata", required=True)
    parser.add_argument(
        "--policy", default=ROOT / "config/hx308_kcat_ml_consensus_v05.json"
    )
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    policy_path = Path(args.policy)
    applicability_path = Path(args.applicability)
    catpred_path = Path(args.catpred)
    turnup_path = Path(args.turnup)
    preparation_metadata_path = Path(args.preparation_metadata)
    catpred_metadata_path = Path(args.catpred_run_metadata)
    turnup_metadata_path = Path(args.turnup_run_metadata)
    policy = json.loads(policy_path.read_text(encoding="utf-8"))
    applicability = read_rows(applicability_path, "\t")
    catpred_receipt = verified_receipt(catpred_metadata_path)
    turnup_receipt = verified_receipt(turnup_metadata_path)
    preparation_receipt = json.loads(
        preparation_metadata_path.read_text(encoding="utf-8")
    )
    prepared_applicability = preparation_receipt["outputs"][
        "prediction_applicability"
    ]
    if file_sha256(applicability_path) != prepared_applicability["sha256"]:
        raise ValueError("Applicability input does not match preparation manifest")
    if file_sha256(catpred_path) != catpred_receipt["output"]["sha256"]:
        raise ValueError("CatPred input does not match its run receipt")
    if file_sha256(turnup_path) != turnup_receipt["output"]["sha256"]:
        raise ValueError("TurNuP input does not match its run receipt")
    rows = build_ml_consensus(
        applicability,
        read_rows(catpred_path, ","),
        read_rows(turnup_path, "\t"),
        policy,
    )
    output_dir = Path(args.output_dir)
    applicability_output = output_dir / "prediction_applicability.tsv"
    consensus_output = output_dir / "kcat_ml_consensus.tsv"
    write_rows(applicability_output, applicability)
    write_rows(consensus_output, rows)
    statuses = Counter(str(row["selection_status"]) for row in rows)
    models = Counter(str(row["models"]) or "none" for row in rows)
    run_manifest = {
        "schema_version": "hx308-kcat-ml-run-manifest-1",
        "policy": file_record(policy_path, portable=True),
        "preparation_receipt": file_record(preparation_metadata_path),
        "prepared_inputs": preparation_receipt["outputs"],
        "catpred": {
            "receipt": file_record(catpred_metadata_path),
            "input": catpred_receipt["input"],
            "output": catpred_receipt["output"],
        },
        "turnup": {
            "receipt": file_record(turnup_metadata_path),
            "input": turnup_receipt["input"],
            "output": turnup_receipt["output"],
        },
        "versioned_outputs": {
            "prediction_applicability": file_record(
                applicability_output, portable=True
            ),
            "kcat_ml_consensus": file_record(consensus_output, portable=True),
        },
        "sequence_handling": (
            "Raw sequence-bearing predictor inputs remain outside Git; versioned "
            "rows retain sequence and chemical-input SHA-256 values."
        ),
    }
    run_manifest_path = output_dir / "run_manifest.json"
    run_manifest_path.write_text(
        json.dumps(run_manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    summary = {
        "schema_version": "hx308-kcat-ml-consensus-summary-1",
        "audited_default_rows": len(rows),
        "selection_status_counts": dict(sorted(statuses.items())),
        "model_coverage_counts": dict(sorted(models.items())),
        "disagreement_review_flags": sum(
            bool(row["review_flag_disagreement"]) for row in rows
        ),
        "wide_interval_review_flags": sum(
            bool(row["review_flag_wide_interval"]) for row in rows
        ),
        "policy": file_record(policy_path, portable=True),
        "run_manifest": file_record(run_manifest_path, portable=True),
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
