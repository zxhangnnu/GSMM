#!/usr/bin/env python3
"""Merge WoLF PSORT and TMbed predictions into auditable HX-308 tables."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.localization import (  # noqa: E402
    integrate_predictions,
    lipid_candidate_rows,
    merge_wolf_fallback,
    merge_tmbed_chunks,
    parse_tmbed,
    parse_wolfpsort,
    read_enhanced_annotation,
    read_fasta,
    sha256_file,
    summarize_predictions,
    write_json,
    write_tsv,
)


def read_chunk_map(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--chunk-map", type=Path, required=True)
    parser.add_argument("--wolf", type=Path, required=True)
    parser.add_argument("--wolf-fallback-map", type=Path, required=True)
    parser.add_argument("--wolf-fallback-output", type=Path, required=True)
    parser.add_argument("--tmbed", type=Path, required=True)
    parser.add_argument("--annotation", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lipid-output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()

    fasta = read_fasta(args.protein)
    wolf = merge_wolf_fallback(
        parse_wolfpsort(args.wolf),
        read_chunk_map(args.wolf_fallback_map),
        parse_wolfpsort(args.wolf_fallback_output),
    )
    tmbed_chunks = parse_tmbed(args.tmbed)
    tmbed = merge_tmbed_chunks(read_chunk_map(args.chunk_map), tmbed_chunks)
    integrated = integrate_predictions(fasta, wolf, tmbed)
    forced_roles = {
        "A1592": "PUFA_synthase_ORF-A_high_confidence_homolog",
        "A1593": "PUFA_synthase_ORF-B_high_confidence_homolog",
        "A1117": "PUFA_synthase_ORF-C_high_confidence_homolog",
    }
    lipid = lipid_candidate_rows(
        integrated,
        read_enhanced_annotation(args.annotation),
        forced_roles=forced_roles,
    )
    summary = summarize_predictions(integrated)
    summary.update({
        "sanitized_protein_sha256": sha256_file(args.protein),
        "wolf_output_sha256": sha256_file(args.wolf),
        "wolf_fallback_output_sha256": sha256_file(args.wolf_fallback_output),
        "tmbed_output_sha256": sha256_file(args.tmbed),
        "integrated_output_path": args.output.as_posix(),
        "lipid_candidate_count": len(lipid),
        "pufa_synthase_gene_ids": ["A1592", "A1593", "A1117"],
    })
    write_tsv(integrated, args.output)
    write_tsv(lipid, args.lipid_output)
    write_json(summary, args.summary)
    print(f"Integrated {len(integrated)} proteins; selected {len(lipid)} lipid candidates")


if __name__ == "__main__":
    main()
