#!/usr/bin/env python3
"""Fetch, verify, and extract the pinned KOfam/KofamScan snapshot."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import tarfile
import urllib.request
from pathlib import Path


FILES = (
    (
        "ko_list.gz",
        "https://www.genome.jp/ftp/db/kofam/ko_list.gz",
        "d418b074049c6687e6f6d119af2981dc4e36c378d43027ecf5cc6778fd27041a",
    ),
    (
        "profiles.tar.gz",
        "https://www.genome.jp/ftp/db/kofam/profiles.tar.gz",
        "038cb13c41bda8f97ba0d57299aebe74042fcc90fbf450cba191448e8c19606f",
    ),
)
SOFTWARE = (
    "kofam_scan-1.3.0.tar.gz",
    "https://www.genome.jp/ftp/tools/kofam_scan/kofam_scan-1.3.0.tar.gz",
    "c50434f9d72d4958549d5f4433a294ec4d55391e295eedff4c4db8d642fca1f6",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_resumable(url: str, path: Path) -> None:
    partial = path.with_suffix(path.suffix + ".part")
    offset = partial.stat().st_size if partial.exists() else 0
    headers = {"User-Agent": "HX308-GSMM/1.0"}
    if offset:
        headers["Range"] = f"bytes={offset}-"
    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request, timeout=300) as response:
        if offset and response.status != 206:
            offset = 0
        mode = "ab" if offset else "wb"
        with partial.open(mode) as output:
            shutil.copyfileobj(response, output, length=1024 * 1024)
    partial.replace(path)


def ensure_file(path: Path, url: str, expected_hash: str) -> None:
    if not path.exists() or sha256_file(path) != expected_hash:
        download_resumable(url, path)
    observed = sha256_file(path)
    if observed != expected_hash:
        raise ValueError(f"SHA-256 mismatch for {path}: {observed} != {expected_hash}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--release", default="2026-06-01")
    parser.add_argument("--access-date", required=True)
    parser.add_argument("--output-root", type=Path, default=Path("data/external/hx308/kofam"))
    args = parser.parse_args()
    release_dir = args.output_root / args.release
    release_dir.mkdir(parents=True, exist_ok=True)
    manifest_files = []
    for filename, url, expected_hash in FILES:
        path = release_dir / filename
        ensure_file(path, url, expected_hash)
        manifest_files.append({
            "path": path.as_posix(), "url": url, "bytes": path.stat().st_size,
            "sha256": expected_hash,
        })
    software_path = args.output_root / SOFTWARE[0]
    ensure_file(software_path, SOFTWARE[1], SOFTWARE[2])
    manifest_files.append({
        "path": software_path.as_posix(), "url": SOFTWARE[1],
        "bytes": software_path.stat().st_size, "sha256": SOFTWARE[2],
    })

    ko_list = release_dir / "ko_list"
    with gzip.open(release_dir / "ko_list.gz", "rb") as source, ko_list.open("wb") as output:
        shutil.copyfileobj(source, output)
    database_dir = release_dir / "database"
    database_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(release_dir / "profiles.tar.gz") as archive:
        archive.extractall(database_dir, filter="data")
    software_dir = args.output_root / "software"
    software_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(software_path) as archive:
        archive.extractall(software_dir, filter="data")
    manifest = {
        "release_label": args.release,
        "accessed": args.access_date,
        "kofamkoala_page": "https://www.genome.jp/tools/kofamkoala/",
        "notes": "Database redistributed locally for research use only; KofamScan is MIT licensed.",
        "files": manifest_files,
    }
    (release_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"verified and extracted KOfam snapshot at {release_dir}")


if __name__ == "__main__":
    main()
