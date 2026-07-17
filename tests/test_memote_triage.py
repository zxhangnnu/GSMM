from __future__ import annotations

import unittest
from pathlib import Path

from gsmm.qa.memote_triage import (
    build_gpr_completeness_gap,
    classify_failed_rows,
    compare_failure_sets,
    policy_for,
    read_json_gz,
    read_scorecard,
    score_delta_decomposition,
    summarize_rows,
)


ROOT = Path(__file__).resolve().parents[1]
CANDIDATE = ROOT / "reports/hx308-stage1-qa/stage1-candidate"
BASELINE = ROOT / "reports/hx308-stage1-qa/ivs1191-baseline"


class MemoteFailureTriageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.rows = classify_failed_rows(
            read_scorecard(CANDIDATE / "memote_scorecard.tsv"),
            read_scorecard(BASELINE / "memote_scorecard.tsv"),
        )
        cls.summary = summarize_rows(cls.rows)

    def test_all_failed_rows_are_classified(self) -> None:
        self.assertEqual(len(self.rows), 135)
        self.assertEqual(self.summary["unique_failed_tests"], 41)
        self.assertEqual(self.summary["inherited_failed_rows"], 110)
        self.assertEqual(self.summary["candidate_new_failed_rows"], 25)
        comparison = compare_failure_sets(
            read_scorecard(CANDIDATE / "memote_scorecard.tsv"),
            read_scorecard(BASELINE / "memote_scorecard.tsv"),
        )
        self.assertEqual(comparison["baseline_failed_rows"], 112)
        self.assertEqual(comparison["net_failed_row_change"], 23)
        self.assertEqual(comparison["baseline_failed_rows_not_failed_in_candidate"], 2)
        self.assertEqual(
            set(comparison["baseline_not_failed_in_candidate_by_test"]),
            {"test_gene_sbo_presence", "test_gene_specific_sbo_presence"},
        )

    def test_every_row_has_actionable_classification(self) -> None:
        for row in self.rows:
            self.assertIn(row["stage1_safe_fix"], {"yes", "no", "conditional"})
            self.assertIn(row["needs_hx_experiment"], {"yes", "no", "conditional"})
            self.assertIn(row["needs_chemistry_curation"], {"yes", "no", "conditional"})
            self.assertIn(row["tool_namespace_not_applicable"], {"yes", "no", "partial"})
            self.assertTrue(row["root_cause"])
            self.assertTrue(row["recommended_action"])

    def test_parameter_specific_namespace_classification(self) -> None:
        self.assertEqual(
            policy_for("test_gene_product_annotation_overview", "ecogene").tool_namespace_not_applicable,
            "yes",
        )
        self.assertEqual(
            policy_for("test_gene_product_annotation_overview", "uniprot").tool_namespace_not_applicable,
            "partial",
        )

    def test_score_delta_reproduces_memote(self) -> None:
        delta = score_delta_decomposition(
            read_json_gz(BASELINE / "memote.json.gz"),
            read_json_gz(CANDIDATE / "memote.json.gz"),
        )
        self.assertAlmostEqual(delta["baseline_total_score_recomputed"], 0.9012434750142468)
        self.assertAlmostEqual(delta["candidate_total_score_recomputed"], 0.7669972649090532)
        self.assertEqual(len(delta["changed_components"]), 6)
        self.assertAlmostEqual(delta["total_score_delta"], -0.1342462101051936)

    def test_gpr_gap_is_explicitly_incomplete(self) -> None:
        import json

        load = lambda path: json.loads(path.read_text(encoding="utf-8"))
        gap = build_gpr_completeness_gap(
            load(ROOT / "data/processed/hx308/model/stage1_candidate/model_card.json"),
            load(ROOT / "reports/hx308-gpr/multimodel/summary.json"),
            load(ROOT / "reports/hx308-metabolic-annotation/ko_consensus_summary.json"),
            load(ROOT / "reports/hx308-metabolic-annotation/eggnog_v2_summary.json"),
            load(ROOT / "reports/hx308-metabolic-annotation/interpro109_all_proteins_summary.json"),
            read_json_gz(CANDIDATE / "memote.json.gz"),
        )
        self.assertEqual(gap["status"], "high_confidence_scaffold_mapped_core_not_complete_stage1")
        self.assertEqual(gap["accepted_core"]["genes"], 202)
        self.assertEqual(gap["accepted_core"]["gpr_reactions"], 471)
        self.assertEqual(gap["accepted_core"]["nonboundary_reactions_without_gpr"], 1392)
        self.assertEqual(gap["three_model_candidate_space"]["unique_hx_candidate_genes"], 1452)


if __name__ == "__main__":
    unittest.main()
