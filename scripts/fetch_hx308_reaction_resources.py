#!/usr/bin/env python3
"""Freeze licensed reaction/transport resource snapshots and emit checksums."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import urllib.request
from datetime import date
from pathlib import Path


RHEA_RELEASE = "141"
MODELSEED_TAG = "v1.1.2"
TRANSYT_COMMIT = "6dca6d1ff9142eda4e55b80c19889b51017ef65a"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(path.suffix + ".part")
    offset = partial.stat().st_size if partial.exists() else 0
    request = urllib.request.Request(url, headers={"Range": f"bytes={offset}-"} if offset else {})
    with urllib.request.urlopen(request, timeout=300) as response:
        append = offset > 0 and getattr(response, "status", None) == 206
        mode = "ab" if append else "wb"
        content_length = int(response.headers.get("Content-Length", "0") or 0)
        expected_size = (offset if append else 0) + content_length if content_length else None
        with partial.open(mode) as output:
            shutil.copyfileobj(response, output)
    if expected_size is not None and partial.stat().st_size != expected_size:
        raise OSError(f"incomplete download for {url}: expected {expected_size} bytes, got {partial.stat().st_size}")
    partial.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-root", type=Path, default=Path("data/external/hx308/reaction-resources"))
    parser.add_argument("--manifest", type=Path, default=Path("reports/hx308-reaction-resources/resource_manifest.tsv"))
    parser.add_argument("--access-date", default=date.today().isoformat())
    args = parser.parse_args()

    downloads = [
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/rhea-release.properties", "rhea/141/rhea-release.properties"),
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/LICENSE.txt", "rhea/141/LICENSE.txt"),
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/tsv/rhea-directions.tsv", "rhea/141/rhea-directions.tsv"),
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/tsv/rhea2ec.tsv", "rhea/141/rhea2ec.tsv"),
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/tsv/rhea2kegg_reaction.tsv", "rhea/141/rhea2kegg_reaction.tsv"),
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/tsv/rhea2metacyc.tsv", "rhea/141/rhea2metacyc.tsv"),
        ("Rhea", RHEA_RELEASE, "CC BY 4.0", "https://ftp.expasy.org/databases/rhea/txt/rhea-reactions.txt.gz", "rhea/141/rhea-reactions.txt.gz"),
        ("TCDB", "snapshot 2026-07-16; HTTP Last-Modified 2025-08-04", "no explicit open-data license located; local research only; no redistribution", "https://tcdb.org/public/tcdb", f"tcdb/{args.access_date}/tcdb.faa"),
        ("TranSyT", TRANSYT_COMMIT, "no LICENSE in official repository; metadata snapshot retained for audit only", f"https://api.github.com/repos/BioSystemsUM/transyt/commits/{TRANSYT_COMMIT}", f"transyt/{TRANSYT_COMMIT}/commit.json"),
        ("TranSyT", TRANSYT_COMMIT, "no LICENSE in official repository; metadata snapshot retained for audit only", f"https://raw.githubusercontent.com/BioSystemsUM/transyt/{TRANSYT_COMMIT}/README.md", f"transyt/{TRANSYT_COMMIT}/README.md"),
    ]
    downloads.extend(
        (
            "ModelSEED",
            MODELSEED_TAG,
            "repository LICENSE is resource-specific; KEGG/MetaCyc-derived fields retain upstream restrictions",
            f"https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/{MODELSEED_TAG}/Biochemistry/reaction_{index:02d}.tsv",
            f"modelseed/{MODELSEED_TAG}/reaction_{index:02d}.tsv",
        )
        for index in range(61)
    )
    downloads.extend(
        (
            "ModelSEED",
            MODELSEED_TAG,
            "repository LICENSE is resource-specific; KEGG/MetaCyc-derived fields retain upstream restrictions",
            f"https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/{MODELSEED_TAG}/Biochemistry/compound_{index:02d}.tsv",
            f"modelseed/{MODELSEED_TAG}/compound_{index:02d}.tsv",
        )
        for index in range(50)
    )
    downloads.extend([
        ("ModelSEED", MODELSEED_TAG, "resource-specific notices", f"https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/{MODELSEED_TAG}/LICENSE", f"modelseed/{MODELSEED_TAG}/LICENSE"),
        ("ModelSEED", MODELSEED_TAG, "tag metadata", f"https://api.github.com/repos/ModelSEED/ModelSEEDDatabase/git/ref/tags/{MODELSEED_TAG}", f"modelseed/{MODELSEED_TAG}/tag.json"),
    ])
    rows: list[dict[str, str | int]] = []
    for resource, version, license_text, url, relative in downloads:
        path = args.output_root / relative
        if not path.exists():
            download(url, path)
        rows.append({
            "resource": resource,
            "version_or_snapshot": version,
            "accessed_at": args.access_date,
            "source_url": url,
            "license_or_usage": license_text,
            "local_path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "status": "downloaded_validated",
        })

    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with args.manifest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({"files": len(rows), "manifest": str(args.manifest)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
