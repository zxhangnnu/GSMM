#!/usr/bin/env python3
"""Search every HX-308 protein against reviewed UniProtKB/Swiss-Prot."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.swissprot_homology import FIELDS, best_hits, read_hits, write_tsv  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--diamond", type=Path, required=True)
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--swissprot", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=32)
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    database = args.work_dir / "uniprot_sprot"
    raw_hits = args.work_dir / "hx308_vs_swissprot.tsv"
    subprocess.run([
        str(args.diamond), "makedb", "--in", str(args.swissprot), "--db", str(database),
    ], check=True)
    subprocess.run([
        str(args.diamond), "blastp", "--query", str(args.proteins), "--db", str(database),
        "--out", str(raw_hits), "--outfmt", "6", *FIELDS,
        "--very-sensitive", "--iterate", "--evalue", "1e-5", "--max-target-seqs", "25",
        "--threads", str(args.threads),
    ], check=True)
    write_tsv(best_hits(read_hits(raw_hits)), args.output)


if __name__ == "__main__":
    main()
