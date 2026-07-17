#!/usr/bin/env python3
"""Summarize a pinned InterProScan run and selected lipid architectures."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.annotation.interpro import protein_architectures, read_interpro_tsv, summarize_interpro  # noqa: E402
from gsmm.annotation.localization import read_fasta  # noqa: E402


KEY_LIPID_GENES = {"A1117", "A1592", "A1593", "A3492", "A4585", "A5946"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-fasta", type=Path, required=True)
    parser.add_argument("--interpro-tsv", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--scope", required=True)
    args = parser.parse_args()

    expected = {record["gene_id"] for record in read_fasta(args.input_fasta)}
    rows = read_interpro_tsv(args.interpro_tsv)
    summary = summarize_interpro(rows, expected)
    summary.update({
        "scope": args.scope,
        "interproscan_release": "5.78-109.0",
        "interpro_release": "109.0",
        "input_fasta_sha256": sha256(args.input_fasta),
        "interpro_tsv_sha256": sha256(args.interpro_tsv),
        "key_lipid_architectures": protein_architectures(rows, KEY_LIPID_GENES & expected),
        "interpretation": "Domain matches support candidate adjudication; they do not independently create reactions or GPRs.",
    })
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.summary.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in summary.items() if key != "key_lipid_architectures"}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
