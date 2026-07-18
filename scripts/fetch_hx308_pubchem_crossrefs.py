#!/usr/bin/env python3
"""Freeze PubChem CID mappings for exact InChIKeys in an HX308 model."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import time
from collections import defaultdict
from io import StringIO
from pathlib import Path

import requests
from cobra.io import read_sbml_model


ROOT = Path(__file__).resolve().parents[1]
ENDPOINT = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
    "inchikey/property/InChIKey/CSV"
)
DOCS_URL = "https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest"
ACCESS_DATE = "2026-07-18"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def display_path(path: Path) -> str:
    """Use repository-relative paths in frozen metadata when possible."""
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT).as_posix()
    except ValueError:
        return resolved.as_posix()


def annotation_values(value: object) -> set[str]:
    if isinstance(value, (list, tuple, set)):
        return {str(item) for item in value if str(item)}
    return {str(value)} if value else set()


def fetch_batch(session: requests.Session, inchikeys: list[str]) -> dict[str, set[str]]:
    response = session.post(
        ENDPOINT,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
        data={"inchikey": ",".join(inchikeys)},
        timeout=120,
    )
    response.raise_for_status()
    output: dict[str, set[str]] = defaultdict(set)
    for row in csv.DictReader(StringIO(response.text)):
        if row.get("InChIKey") and row.get("CID", "").isdigit():
            output[row["InChIKey"]].add(row["CID"])
    return output


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model",
        type=Path,
        default=ROOT / "models/hx308/stage1/v0.2/iHX308-GENRE-v0.2-full.xml",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=(
            ROOT / "data/external/hx308/pubchem/2026-07-18/"
            "hx308_inchikey_to_cid.tsv"
        ),
    )
    parser.add_argument(
        "--metadata",
        type=Path,
        default=(
            ROOT / "data/external/hx308/pubchem/2026-07-18/"
            "run_metadata.json"
        ),
    )
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--delay-seconds", type=float, default=0.25)
    args = parser.parse_args()
    if not 1 <= args.batch_size <= 100:
        parser.error("--batch-size must be between 1 and 100")

    model = read_sbml_model(args.model)
    inchikeys = sorted({
        identifier
        for metabolite in model.metabolites
        for identifier in annotation_values(metabolite.annotation.get("inchikey"))
    })
    mappings: dict[str, set[str]] = defaultdict(set)
    session = requests.Session()
    for offset in range(0, len(inchikeys), args.batch_size):
        batch = inchikeys[offset:offset + args.batch_size]
        last_error: Exception | None = None
        for attempt in range(3):
            try:
                result = fetch_batch(session, batch)
                for inchikey, cids in result.items():
                    mappings[inchikey].update(cids)
                last_error = None
                break
            except requests.RequestException as error:
                last_error = error
                time.sleep(2 ** attempt)
        if last_error is not None:
            print(f"ERROR: PubChem request failed: {last_error}", file=sys.stderr)
            return 2
        time.sleep(args.delay_seconds)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("inchikey", "pubchem_cids", "query_status"),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for inchikey in inchikeys:
            cids = sorted(mappings.get(inchikey, set()), key=int)
            writer.writerow({
                "inchikey": inchikey,
                "pubchem_cids": ";".join(cids),
                "query_status": "mapped" if cids else "not_found",
            })

    metadata = {
        "schema_version": "1.0.0",
        "source": "PubChem PUG REST",
        "official_endpoint": ENDPOINT,
        "documentation": DOCS_URL,
        "access_date": ACCESS_DATE,
        "query_namespace": "InChIKey",
        "output_namespace": "PubChem CID",
        "matching_rule": "exact InChIKey lookup; all returned CIDs retained",
        "model_path": display_path(args.model),
        "model_sha256": sha256_file(args.model),
        "input_inchikey_count": len(inchikeys),
        "mapped_inchikey_count": sum(bool(mappings.get(key)) for key in inchikeys),
        "unmapped_inchikey_count": sum(not mappings.get(key) for key in inchikeys),
        "cid_link_count": sum(len(mappings.get(key, set())) for key in inchikeys),
        "mapping_path": display_path(args.output),
        "mapping_sha256": sha256_file(args.output),
    }
    args.metadata.parent.mkdir(parents=True, exist_ok=True)
    args.metadata.write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(metadata, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
