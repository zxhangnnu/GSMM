#!/usr/bin/env python3
"""Prepare and optionally run the HX-308/Aurli1 OrthoFinder analysis."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def normalize_fasta(source: Path, destination: Path, species: str) -> int:
    destination.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    seen = set()
    with source.open(encoding="utf-8") as inp, destination.open("w", encoding="utf-8") as out:
        for line in inp:
            if line.startswith(">"):
                raw = line[1:].split()[0]
                if species == "HX308":
                    identifier = raw
                else:
                    match = re.match(r"jgi\|Aurli1\|(\d+)\|", raw)
                    if not match:
                        raise ValueError(f"Unexpected Aurli1 header: {raw}")
                    identifier = f"Aurli1_{match.group(1)}"
                if identifier in seen:
                    raise ValueError(f"Duplicate normalized identifier: {identifier}")
                seen.add(identifier)
                count += 1
                out.write(f">{identifier}\n")
            else:
                out.write(line.replace("*", ""))
    return count


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hx", type=Path, default=ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep")
    parser.add_argument("--aurli1", type=Path, default=ROOT / "data/external/hx308/aurli1_proteome/Aurli1_GeneCatalog_proteins_20120618.aa.fasta")
    parser.add_argument("--orthofinder", type=Path, default=ROOT / "data/external/hx308/software/orthofinder-3.1.5-venv/bin/orthofinder")
    parser.add_argument("--work-dir", type=Path, default=ROOT / "data/processed/hx308/orthology/orthofinder3.1.5_hx308_aurli1")
    parser.add_argument("--threads", type=int, default=64)
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()

    inputs = args.work_dir / "input_proteomes"
    # Keep the existing OrthoFinder result directory intact.  Only the two
    # normalized FASTA inputs are reproducibly overwritten; a manifest-only
    # invocation must never delete a completed analysis.
    inputs.mkdir(parents=True, exist_ok=True)
    hx_count = normalize_fasta(args.hx, inputs / "HX308.faa", "HX308")
    aurli_count = normalize_fasta(args.aurli1, inputs / "Aurli1.faa", "Aurli1")
    manifest = {
        "tool": "OrthoFinder 3.1.5",
        "source_commit": "0b19747bd6f4e8f7a35d0d7ef6454eeca9bf159d",
        "license": "GPL-3.0 (repository LICENSE; pyproject metadata says LGPL-3.0-only, recorded as an upstream inconsistency)",
        "method": "two-proteome orthogroup/paralog discovery; no species-tree claim",
        "inputs": {
            "HX308": {"path": str(args.hx.relative_to(ROOT)), "proteins": hx_count, "sha256": sha256(args.hx)},
            "Aurli1": {"path": str(args.aurli1.relative_to(ROOT)), "proteins": aurli_count, "sha256": sha256(args.aurli1)},
        },
        "command": [str(args.orthofinder), "-f", str(inputs), "-t", str(args.threads), "-a", str(args.threads), "-M", "dendroblast", "-n", "HX308_Aurli1"],
    }
    args.work_dir.mkdir(parents=True, exist_ok=True)
    (args.work_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    if args.run:
        subprocess.run(manifest["command"], check=True)
    else:
        print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
