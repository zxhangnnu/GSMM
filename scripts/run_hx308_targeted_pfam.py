#!/usr/bin/env python3
"""Scan all priority HX-308 lipid proteins against a pinned Pfam library."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.pfam_domains import (  # noqa: E402
    parse_domtblout,
    summarize_domains,
    write_summary,
    write_tsv,
)


def read_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                if not current or current in sequences:
                    raise ValueError(f"Invalid or duplicate FASTA ID at {path}:{line_number}")
                sequences[current] = []
            elif current is None:
                raise ValueError(f"Sequence before first FASTA header at {path}:{line_number}")
            else:
                sequences[current].append(line)
    return {gene_id: "".join(parts) for gene_id, parts in sequences.items()}


def read_targets(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return sorted({row["gene_id"] for row in rows})


def write_fasta(sequences: dict[str, str], gene_ids: list[str], path: Path) -> None:
    missing = sorted(set(gene_ids) - set(sequences))
    if missing:
        raise ValueError(f"Priority genes absent from protein FASTA: {missing}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for gene_id in gene_ids:
            sequence = sequences[gene_id]
            handle.write(f">{gene_id}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--targets", type=Path, required=True)
    parser.add_argument("--pfam-hmm", type=Path, required=True)
    parser.add_argument("--hmmpress", type=Path, required=True)
    parser.add_argument("--hmmscan", type=Path, required=True)
    parser.add_argument("--cpu", type=int, default=16)
    parser.add_argument("--target-fasta", type=Path, required=True)
    parser.add_argument("--domtblout", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--output-summary", type=Path, required=True)
    args = parser.parse_args()

    gene_ids = read_targets(args.targets)
    sequences = read_fasta(args.protein)
    write_fasta(sequences, gene_ids, args.target_fasta)
    pressed = Path(str(args.pfam_hmm) + ".h3m")
    if not pressed.exists():
        subprocess.run([str(args.hmmpress), "-f", str(args.pfam_hmm)], check=True)
    args.domtblout.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([
        str(args.hmmscan), "--cut_ga", "--cpu", str(args.cpu),
        "--domtblout", str(args.domtblout), "-o", "/dev/null",
        str(args.pfam_hmm), str(args.target_fasta),
    ], check=True)
    rows = parse_domtblout(args.domtblout)
    write_tsv(rows, args.output_tsv)
    summary = summarize_domains(rows, set(gene_ids))
    summary.update({"pfam_release": "Pfam38.2", "hmmer_cutoff": "gathering_threshold"})
    write_summary(summary, args.output_summary)
    print(f"targets: {len(gene_ids)}; domain hits: {len(rows)}")


if __name__ == "__main__":
    main()
