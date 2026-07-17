#!/usr/bin/env python3
"""Audit balanced chemistry for KEGG reaction candidates absent from all templates."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.reaction_mapping.external_chemistry import (  # noqa: E402
    audit_external_kegg_chemistry,
    write_audit,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--kegg-mapping", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv")
    parser.add_argument("--template-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv")
    parser.add_argument("--reaction-evidence", type=Path, default=ROOT / "data/processed/hx308/reaction_mapping/hx308_full_reaction_candidates.tsv")
    parser.add_argument("--modelseed-root", type=Path, default=ROOT / "data/external/hx308/reaction-resources/modelseed/v1.1.2")
    parser.add_argument("--output", type=Path, default=ROOT / "reports/hx308-reaction-resources/external_kegg_chemistry_audit.tsv")
    parser.add_argument("--summary", type=Path, default=ROOT / "reports/hx308-reaction-resources/external_kegg_chemistry_summary.json")
    args = parser.parse_args()
    rows = audit_external_kegg_chemistry(
        args.kegg_mapping,
        args.template_ledger,
        args.reaction_evidence,
        sorted(args.modelseed_root.glob("reaction_*.tsv")),
        sorted(args.modelseed_root.glob("compound_*.tsv")),
    )
    write_audit(rows, args.output)
    summary = {
        "external_kegg_reactions": len(rows),
        "external_candidate_genes": len({g for row in rows for g in row["gene_ids"].split(";") if g}),
        "chemistry_state_counts": dict(sorted(Counter(row["chemistry_state"] for row in rows).items())),
        "reason_counts": dict(sorted(Counter(row["reason"] for row in rows).items())),
        "model_ready_balanced_candidates": sum(
            row["chemistry_state"] == "A_balanced_database_chemistry_candidate" for row in rows
        ),
        "interpretation": (
            "Balanced database chemistry is necessary but not sufficient. Gene specificity, GPR logic, "
            "compartment, direction and network integration are separate acceptance gates."
        ),
    }
    args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
