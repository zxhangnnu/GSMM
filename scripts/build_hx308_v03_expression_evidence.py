#!/usr/bin/env python3
"""Map WT 48 h RNA abundance to HX-308 model genes and GPRs."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.qa.v03_expression_evidence import build_expression_evidence  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model",
        type=Path,
        default=ROOT / "models/hx308/stage1/v0.3/iHX308-GEM-v0.3-simulation-ready.xml",
    )
    parser.add_argument(
        "--tpm-matrix",
        type=Path,
        default=ROOT / "data/processed/hx308/v03/omics/transcriptome/gene_tpm_matrix.tsv",
    )
    parser.add_argument(
        "--rna-qc",
        type=Path,
        default=ROOT / "reports/hx308-v03-rnaseq-qc/summary.json",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=ROOT / "data/processed/hx308/v03/omics/model_expression_evidence",
    )
    parser.add_argument(
        "--report-directory",
        type=Path,
        default=ROOT / "reports/hx308-v03-expression-evidence",
    )
    args = parser.parse_args()
    try:
        summary = build_expression_evidence(
            repo_root=ROOT,
            model_path=args.model.resolve(),
            tpm_path=args.tpm_matrix.resolve(),
            rna_qc_path=args.rna_qc.resolve(),
            output_dir=args.output_directory.resolve(),
            report_dir=args.report_directory.resolve(),
        )
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True))
    return 0 if summary["status"] == "PASS" else 3


if __name__ == "__main__":
    raise SystemExit(main())
