#!/usr/bin/env python3
"""Fetch a rate-limited academic KEGG REST mapping snapshot."""

from __future__ import annotations

import argparse
import hashlib
import json
import time
import urllib.request
from pathlib import Path


BASE_URL = "https://rest.kegg.jp"
ENDPOINTS = (
    "info/kegg",
    "link/reaction/ko",
    "link/enzyme/ko",
    "link/module/ko",
    "link/pathway/ko",
    "list/reaction",
    "list/module",
    "list/pathway",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--access-date", required=True)
    parser.add_argument("--output-root", type=Path, default=Path("data/external/hx308/kegg"))
    args = parser.parse_args()
    output_dir = args.output_root / args.access_date
    output_dir.mkdir(parents=True, exist_ok=True)
    files = []
    for index, endpoint in enumerate(ENDPOINTS):
        if index:
            time.sleep(0.4)  # KEGG requests academic users to remain at or below 3 calls/s.
        url = f"{BASE_URL}/{endpoint}"
        path = output_dir / f"{endpoint.replace('/', '__')}.tsv"
        request = urllib.request.Request(url, headers={"User-Agent": "HX308-GSMM/1.0"})
        with urllib.request.urlopen(request, timeout=300) as response:
            path.write_bytes(response.read())
        files.append({
            "endpoint": endpoint,
            "url": url,
            "path": path.as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        })
    manifest = {
        "accessed": args.access_date,
        "usage_scope": "academic",
        "api_policy_url": "https://www.kegg.jp/kegg/api.html",
        "files": files,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"downloaded {len(files)} KEGG REST resources to {output_dir}")


if __name__ == "__main__":
    main()
