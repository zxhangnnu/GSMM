#!/usr/bin/env python3
"""Search all HX-308 proteins against the curated PMC11951076 lipid reference."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.lipid_homology import (  # noqa: E402
    best_hits_by_family,
    read_diamond_hits,
    read_reference_metadata,
    write_tsv,
)


FIELDS = (
    "qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
    "evalue bitscore qlen slen qcovhsp scovhsp"
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--diamond", type=Path, required=True)
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--reference-fasta", type=Path, required=True)
    parser.add_argument("--reference-metadata", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=32)
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    database = args.work_dir / "pmc11951076_table_s2"
    raw_hits = args.work_dir / "hx308_vs_pmc11951076_table_s2.tsv"
    subprocess.run([
        str(args.diamond), "makedb", "--in", str(args.reference_fasta), "--db", str(database),
    ], check=True)
    subprocess.run([
        str(args.diamond), "blastp", "--query", str(args.proteins), "--db", str(database),
        "--out", str(raw_hits), "--outfmt", "6", *FIELDS.split(),
        "--very-sensitive", "--evalue", "1e-5", "--max-target-seqs", "200",
        "--threads", str(args.threads),
    ], check=True)
    rows = best_hits_by_family(
        read_diamond_hits(raw_hits), read_reference_metadata(args.reference_metadata)
    )
    write_tsv(rows, args.output)


if __name__ == "__main__":
    main()
