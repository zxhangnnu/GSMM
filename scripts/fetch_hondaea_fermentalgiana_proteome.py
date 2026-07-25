#!/usr/bin/env python3
"""Fetch and checksum the public UniProt FCC1311 reference proteome."""

from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from datetime import date
from pathlib import Path


PROTEOME = "UP000241890"
BASE = "https://rest.uniprot.org/uniprotkb/stream"
FASTA_URL = f"{BASE}?format=fasta&query=%28proteome%3A{PROTEOME}%29"
TSV_FIELDS = (
    "accession,id,protein_name,gene_names,organism_id,length,xref_refseq,"
    "xref_embl,ec,go_id"
)
TSV_URL = (
    f"{BASE}?format=tsv&fields={TSV_FIELDS}"
    f"&query=%28proteome%3A{PROTEOME}%29"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download(url: str, path: Path) -> dict[str, str]:
    request = urllib.request.Request(
        url, headers={"User-Agent": "GSMM-HX308-reconstruction/1.0"}
    )
    with urllib.request.urlopen(request, timeout=180) as response:
        payload = response.read()
        allowed_headers = {
            "date",
            "x-api-deployment-date",
            "x-total-results",
            "x-uniprot-release",
            "x-uniprot-release-date",
        }
        headers = {
            key.lower(): value
            for key, value in response.headers.items()
            if key.lower() in allowed_headers
        }
    if not payload:
        raise RuntimeError(f"Empty response from {url}")
    path.write_bytes(payload)
    return headers


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    retrieval_date = date.today().isoformat()
    output = args.output_root / PROTEOME / retrieval_date
    output.mkdir(parents=True, exist_ok=True)
    files = {
        "fasta": (FASTA_URL, output / f"{PROTEOME}.fasta"),
        "annotations": (TSV_URL, output / f"{PROTEOME}.annotations.tsv"),
    }
    response_headers: dict[str, dict[str, str]] = {}
    for role, (url, path) in files.items():
        if args.force or not path.exists():
            response_headers[role] = download(url, path)
        else:
            raise FileExistsError(
                f"{path} already exists; use --force for a new retrieval "
                "whose response headers will be recorded"
            )
    releases = {
        headers.get("x-uniprot-release", "")
        for headers in response_headers.values()
    }
    release_dates = {
        headers.get("x-uniprot-release-date", "")
        for headers in response_headers.values()
    }
    if len(releases) != 1 or "" in releases:
        raise RuntimeError(f"Inconsistent or missing UniProt releases: {releases}")
    if len(release_dates) != 1 or "" in release_dates:
        raise RuntimeError(
            f"Inconsistent or missing UniProt release dates: {release_dates}"
        )
    manifest = {
        "species": "Hondaea fermentalgiana",
        "strain": "FCC1311",
        "ncbi_taxonomy_id": 2315210,
        "uniprot_proteome": PROTEOME,
        "wgs_accession": "BEYU01",
        "retrieval_date": retrieval_date,
        "uniprot_release": next(iter(releases)),
        "uniprot_release_date": next(iter(release_dates)),
        "license": "UniProt database copyrightable elements: CC BY 4.0",
        "license_url": "https://www.uniprot.org/help/license",
        "files": {
            role: {
                "url": url,
                "path": path.resolve().as_posix(),
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
                "response_headers": response_headers[role],
            }
            for role, (url, path) in files.items()
        },
    }
    manifest_path = output / "source_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    (output / "uniprot_response_headers.json").write_text(
        json.dumps(response_headers, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(manifest_path)


if __name__ == "__main__":
    main()
