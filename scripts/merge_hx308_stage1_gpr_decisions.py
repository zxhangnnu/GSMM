#!/usr/bin/env python3
"""Create a non-building merge preview for accepted non-lipid and lipid GPRs."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.decision_merge import MERGED_FIELDS, merge_accepted_decisions  # noqa: E402
from gsmm.model_build.stage1 import read_frozen_gene_ids, validate_dependencies  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--decisions", type=Path, default=ROOT / "config/hx308_stage1_accepted_gpr_decisions.tsv")
    parser.add_argument("--lipid-overrides", type=Path, default=ROOT / "config/hx308_stage1_lipid_overrides.tsv")
    parser.add_argument("--dependencies", type=Path, default=ROOT / "config/hx308_stage1_enzyme_dependencies.tsv")
    parser.add_argument("--protein", type=Path, default=ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep")
    parser.add_argument("--output", type=Path, default=ROOT / "reports/hx308-gpr/lipid-manual-adjudication/accepted_union_preview.tsv")
    parser.add_argument("--summary", type=Path, default=ROOT / "reports/hx308-gpr/lipid-manual-adjudication/accepted_union_preview.json")
    args = parser.parse_args()
    rows = merge_accepted_decisions(args.decisions, args.lipid_overrides)
    accepted_dependencies, unresolved_dependencies = validate_dependencies(
        args.dependencies, read_frozen_gene_ids(args.protein)
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MERGED_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "status": "merge_preview_only_no_model_build",
        "accepted_rows": len(rows),
        "record_type_counts": dict(sorted(Counter(row["record_type"] for row in rows).items())),
        "unique_reactions": len({row["reaction_id"] for row in rows}),
        "collision_count": 0,
        "accepted_dependency_count": len(accepted_dependencies),
        "unresolved_dependency_count": len(unresolved_dependencies),
        "pfa_pathway_complex_provenance_dependency_count": sum(
            row["dependency_type"] == "PUFA_pathway_complex_provenance_not_elementary_reaction_GPR"
            for row in accepted_dependencies
        ),
        "pfa_pathway_complex_terminal_reactions": sorted({
            row["reaction_id"] for row in accepted_dependencies
            if row["dependency_type"] == "PUFA_pathway_complex_provenance_not_elementary_reaction_GPR"
        }),
        "pfa_pathway_complex_genes": sorted({
            row["gene_id"] for row in accepted_dependencies
            if row["dependency_type"] == "PUFA_pathway_complex_provenance_not_elementary_reaction_GPR"
        }),
        "pfa_processive_system_gate_reaction_count": sum(
            row["record_type"] == "lipid_override"
            and row["decision_source"] == "manual_lipid_override:PUFA_processive_complex_system_level_gate"
            for row in rows
        ),
        "pfa_processive_system_gate_gpr": "A1592 and A1593 and A1117",
        "pptase_separate_reaction": "AUR1141:A4585",
        "model_build": "ready_for_explicit_builder_input; this file is an audit preview, not a builder input",
        "output": str(args.output.resolve().relative_to(ROOT.resolve())),
    }
    args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
