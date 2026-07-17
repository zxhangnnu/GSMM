#!/usr/bin/env python3
"""Summarize KofamScan calls and compare them with supplier KO annotations."""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.kofam_results import (  # noqa: E402
    compare_hits,
    read_accepted_kofam_hits,
    read_supplier_kos,
    summarize,
    write_summary,
    write_tsv,
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--detail-tsv", type=Path, required=True)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--exclude-gene", action="append", default=[])
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--ko-list", type=Path, required=True)
    parser.add_argument("--kofam-release", required=True)
    parser.add_argument("--kofam-scan-version", required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--output-summary", type=Path, required=True)
    args = parser.parse_args()
    supplier = read_supplier_kos(args.evidence)
    rows = compare_hits(read_accepted_kofam_hits(args.detail_tsv), supplier, set(args.exclude_gene))
    summary = summarize(rows, supplier)
    summary["provenance"] = {
        "protein_path": args.protein.as_posix(),
        "protein_sha256": sha256_file(args.protein),
        "profile_path": args.profile.as_posix(),
        "profile_entry_count": sum(
            1 for line in args.profile.read_text(encoding="utf-8").splitlines()
            if line and not line.startswith("#")
        ),
        "ko_list_path": args.ko_list.as_posix(),
        "ko_list_sha256": sha256_file(args.ko_list),
        "kofam_release": args.kofam_release,
        "kofam_scan_version": args.kofam_scan_version,
        "detail_tsv_sha256": sha256_file(args.detail_tsv),
        "acceptance_rule": "KofamScan marker '*' (score >= KO-specific adaptive threshold)",
    }
    write_tsv(rows, args.output_tsv)
    write_summary(summary, args.output_summary)
    print(f"genes with accepted KOfam KO: {summary['genes_with_accepted_kofam_ko']}")
    print(f"new KO-annotated genes: {summary['genes_newly_assigned_a_ko']}")


if __name__ == "__main__":
    main()
