#!/usr/bin/env python3
"""Fetch and verify the smaller all-proteome homology resources."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path


RESOURCES = {
    "diamond": {
        "url": "https://github.com/bbuchfink/diamond/releases/download/v2.2.4/diamond-linux64.tar.gz",
        "size": 9_786_131,
        "sha256": "b974b61a4e46c2113cf837dacdedf7ae7c78f3d4a6e558e654f0869647317975",
        "directory": "data/external/hx308/software/diamond-2.2.4",
        "filename": "diamond-linux64.tar.gz",
    },
    "swissprot": {
        "url": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz",
        "size": 93_706_469,
        "sha256": "b774748a050fd3de0bf2ad49b359ed59a2c2b02c89df3fe0679fafa446751794",
        "directory": "data/external/hx308/uniprot/2026_02",
        "filename": "uniprot_sprot.fasta.gz",
    },
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--aria2c", type=Path, required=True)
    parser.add_argument("--resource", choices=("diamond", "swissprot", "all"), default="all")
    args = parser.parse_args()
    selected = RESOURCES if args.resource == "all" else {args.resource: RESOURCES[args.resource]}
    records = []
    for name, spec in selected.items():
        directory = Path(str(spec["directory"]))
        directory.mkdir(parents=True, exist_ok=True)
        destination = directory / str(spec["filename"])
        if not destination.is_file() or destination.stat().st_size != spec["size"]:
            subprocess.run([
                str(args.aria2c), "--continue=true", "--allow-overwrite=true",
                "--max-tries=0", "--retry-wait=2", "--timeout=60",
                "--max-connection-per-server=16", "--split=16", "--min-split-size=1M",
                "--file-allocation=none", f"--dir={directory}", f"--out={spec['filename']}",
                str(spec["url"]),
            ], check=True)
        observed = sha256_file(destination)
        if destination.stat().st_size != spec["size"] or observed != spec["sha256"]:
            raise RuntimeError(f"Verification failed for {name}: size/hash mismatch")
        if name == "diamond" and not (directory / "diamond").is_file():
            subprocess.run(["tar", "-xzf", str(destination), "-C", str(directory)], check=True)
        records.append({
            "resource": name, "url": spec["url"], "size": spec["size"],
            "sha256": observed, "local_path": str(destination),
        })
    manifest_root = Path("data/external/hx308/orthology")
    manifest_root.mkdir(parents=True, exist_ok=True)
    (manifest_root / "resource_manifest.json").write_text(json.dumps({
        "verified_utc": datetime.now(timezone.utc).isoformat(), "resources": records,
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
