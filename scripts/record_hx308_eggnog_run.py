#!/usr/bin/env python3
"""Validate completed eggNOG outputs and issue the manifest used by summaries."""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.orthology import (  # noqa: E402
    read_emapper_annotations,
    read_fasta_lengths,
    sha256_file,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--annotations", type=Path, required=True)
    parser.add_argument("--seed-orthologs", type=Path, required=True)
    parser.add_argument("--orthologs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mode", default="no_search_dbmem_from_verified_complete_hits")
    args = parser.parse_args()
    proteins = read_fasta_lengths(args.proteins)
    annotations = read_emapper_annotations(args.annotations)
    query_key = "query" if annotations and "query" in annotations[0] else "query_name"
    annotation_ids = [row[query_key] for row in annotations]
    if len(annotation_ids) != len(set(annotation_ids)):
        raise RuntimeError("Completed eggNOG annotations contain duplicate query IDs")
    if set(annotation_ids) - set(proteins):
        raise RuntimeError("Completed eggNOG annotations contain unknown query IDs")
    seed_ids = []
    with args.seed_orthologs.open(encoding="utf-8") as handle:
        for raw_line in handle:
            if raw_line.strip() and not raw_line.startswith("#"):
                seed_ids.append(raw_line.split("\t", 1)[0])
    if len(seed_ids) != len(set(seed_ids)):
        raise RuntimeError("Seed ortholog table contains duplicate query IDs")
    if set(annotation_ids) != set(seed_ids):
        raise RuntimeError(
            "Annotation query IDs do not exactly match the verified complete seed-hit set"
        )
    if not args.orthologs.is_file() or args.orthologs.stat().st_size == 0:
        raise RuntimeError("Ortholog evidence output is missing or empty")
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "annotation_completed": True,
        "software": "eggNOG-mapper",
        "software_version": "2.1.15",
        "database_version": "eggNOG 5.0.2",
        "mode": args.mode,
        "protein_query_count": len(proteins),
        "protein_sha256": sha256_file(args.proteins),
        "queries_with_seed_hit": len(seed_ids),
        "annotation_records": len(annotation_ids),
        "annotations_sha256": sha256_file(args.annotations),
        "orthologs_sha256": sha256_file(args.orthologs),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
