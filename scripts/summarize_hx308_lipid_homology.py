#!/usr/bin/env python3
"""Create tracked audit artifacts from targeted lipid-family homology results."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--raw-hits", type=Path, required=True)
    parser.add_argument("--high-confidence", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    with args.input.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    raw_query_ids = []
    with args.raw_hits.open(encoding="utf-8") as handle:
        for raw_line in handle:
            if raw_line.strip():
                raw_query_ids.append(raw_line.split("\t", 1)[0])
    retained = [row for row in rows if row["evidence_class"] != "weak_or_ambiguous"]
    args.high_confidence.parent.mkdir(parents=True, exist_ok=True)
    with args.high_confidence.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(retained[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(retained)

    pfa = [row for row in retained if row["reference_family"].startswith("Pfa")]
    summary = {
        "reference": "PMC11951076 official Supplementary Table S2",
        "reference_workbook_sha256": "fdb99f8a2fadc34334bac9e300581ef657801fa08244d3b96720d531b62bee53",
        "reference_proteins": 375,
        "search_software": "DIAMOND 2.2.4",
        "query_scope": "all 9326 HX-308 proteins",
        "raw_pairwise_alignments": len(raw_query_ids),
        "queries_with_any_targeted_hit": len(set(raw_query_ids)),
        "best_query_family_pairs": len(rows),
        "evidence_class_counts": dict(Counter(row["evidence_class"] for row in rows)),
        "strong_full_like_genes": len({
            row["gene_id"] for row in rows if row["evidence_class"] == "strong_full_like"
        }),
        "retained_strong_or_partial_query_family_pairs": len(retained),
        "pufa_synthase_review": {
            "A1592": "PfaA: 93.1% identity; query and Ssc reference both fully covered",
            "A1593": "PfaB: 99.3% identity to the internal 2045-aa region of longer predicted Ssc_PfaB; however curated ATCC26185 PfaB is 2049 aa and fully covers HX, so this is a reference gene-model conflict, not evidence of truncation by itself",
            "A1117": "PfaC: 100% identity to the internal 1502-aa region of longer predicted Ssc_PfaC; however curated ATCC26185 PfaC is 1497 aa and fully covers HX, so this is a reference gene-model conflict, not evidence of truncation by itself",
            "A2597": "only weak local PfaA-like evidence (29.8% identity, 17.8% query coverage); domain-level adjudication required",
            "A3492": "only a 72-aa local PfaA-like hit; supplier FAS2 evidence remains separate and requires full domain scan",
        },
        "pfa_retained_rows": len(pfa),
        "interpretation_guardrail": (
            "Targeted homology proposes family candidates, not final GPRs; substrate specificity, "
            "subcellular localization, domains, paralogy and partial/fused gene models must be resolved."
        ),
    }
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.summary.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
