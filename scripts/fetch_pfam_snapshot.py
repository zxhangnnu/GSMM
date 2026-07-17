#!/usr/bin/env python3
"""Fetch and verify the pinned Pfam-A HMM library used by HX-308."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import urllib.request
from pathlib import Path


BASE_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.2"
RELEASE = "Pfam38.2"
FILES = ("Pfam-A.hmm.gz", "Pfam-A.hmm.dat.gz", "Pfam.version.gz", "md5_checksums", "relnotes.txt")


def file_digest(path: Path, algorithm: str) -> str:
    digest = hashlib.new(algorithm)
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
        with partial.open("ab" if offset else "wb") as output:
            shutil.copyfileobj(response, output, length=1024 * 1024)
    partial.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--access-date", required=True)
    parser.add_argument(
        "--output-dir", type=Path,
        default=Path("data/external/hx308/pfam/Pfam38.2"),
    )
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for filename in FILES:
        path = args.output_dir / filename
        if not path.exists():
            download_resumable(f"{BASE_URL}/{filename}", path)

    expected = {}
    for line in (args.output_dir / "md5_checksums").read_text(encoding="utf-8").splitlines():
        digest, filename = line.split(maxsplit=1)
        expected[filename] = digest
    records = []
    for filename in FILES:
        path = args.output_dir / filename
        if filename in expected and file_digest(path, "md5") != expected[filename]:
            raise ValueError(f"MD5 mismatch for {path}")
        records.append({
            "path": path.as_posix(),
            "url": f"{BASE_URL}/{filename}",
            "bytes": path.stat().st_size,
            "md5": file_digest(path, "md5"),
            "sha256": file_digest(path, "sha256"),
        })

    hmm_path = args.output_dir / "Pfam-A.hmm"
    if not hmm_path.exists():
        with gzip.open(args.output_dir / "Pfam-A.hmm.gz", "rb") as source, hmm_path.open("wb") as output:
            shutil.copyfileobj(source, output, length=1024 * 1024)
    manifest = {
        "release": RELEASE,
        "accessed": args.access_date,
        "official_url": BASE_URL,
        "usage": "Pfam data are used locally for research; source files remain Git-ignored.",
        "files": records,
        "extracted_hmm": {
            "path": hmm_path.as_posix(),
            "bytes": hmm_path.stat().st_size,
            "sha256": file_digest(hmm_path, "sha256"),
        },
    }
    (args.output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"verified {RELEASE} at {args.output_dir}")


if __name__ == "__main__":
    main()
