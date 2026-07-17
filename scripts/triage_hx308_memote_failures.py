#!/usr/bin/env python3
"""Compare HX-308 candidate MEMOTE failures with the iVS1191 baseline."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.memote_triage import (  # noqa: E402
    build_gpr_completeness_gap,
    classify_failed_rows,
    compare_failure_sets,
    read_json_gz,
    read_scorecard,
    render_markdown,
    score_delta_decomposition,
    summarize_rows,
    write_json,
    write_tsv,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate-directory", type=Path, required=True)
    parser.add_argument("--baseline-directory", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    parser.add_argument("--candidate-model-card", type=Path, default=REPO_ROOT / "data/processed/hx308/model/stage1_candidate/model_card.json")
    parser.add_argument("--multimodel-summary", type=Path, default=REPO_ROOT / "reports/hx308-gpr/multimodel/summary.json")
    parser.add_argument("--ko-consensus-summary", type=Path, default=REPO_ROOT / "reports/hx308-metabolic-annotation/ko_consensus_summary.json")
    parser.add_argument("--eggnog-summary", type=Path, default=REPO_ROOT / "reports/hx308-metabolic-annotation/eggnog_v2_summary.json")
    parser.add_argument("--interpro-summary", type=Path, default=REPO_ROOT / "reports/hx308-metabolic-annotation/interpro109_all_proteins_summary.json")
    args = parser.parse_args()

    candidate_rows = read_scorecard(args.candidate_directory / "memote_scorecard.tsv")
    baseline_rows = read_scorecard(args.baseline_directory / "memote_scorecard.tsv")
    rows = classify_failed_rows(candidate_rows, baseline_rows)
    summary = summarize_rows(rows)
    failure_comparison = compare_failure_sets(candidate_rows, baseline_rows)
    baseline_payload = read_json_gz(args.baseline_directory / "memote.json.gz")
    candidate_payload = read_json_gz(args.candidate_directory / "memote.json.gz")
    score_delta = score_delta_decomposition(baseline_payload, candidate_payload)
    load_json = lambda path: json.loads(path.read_text(encoding="utf-8"))
    gpr_gap = build_gpr_completeness_gap(
        load_json(args.candidate_model_card),
        load_json(args.multimodel_summary),
        load_json(args.ko_consensus_summary),
        load_json(args.eggnog_summary),
        load_json(args.interpro_summary),
        candidate_payload,
    )

    output_prefix = args.output_prefix
    tsv_path = output_prefix.with_suffix(".tsv")
    json_path = output_prefix.with_suffix(".json")
    md_path = output_prefix.with_suffix(".md")
    write_tsv(rows, tsv_path)
    write_json({
        "summary": summary,
        "failure_set_comparison": failure_comparison,
        "score_delta": score_delta,
        "gpr_completeness_gap": gpr_gap,
        "rows": rows,
    }, json_path)
    md_path.write_text(render_markdown(summary, score_delta, gpr_gap, failure_comparison), encoding="utf-8")
    print(f"classified={len(rows)} unique_tests={summary['unique_failed_tests']} output={output_prefix}")


if __name__ == "__main__":
    main()
