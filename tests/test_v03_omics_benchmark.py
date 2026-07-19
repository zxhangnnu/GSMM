from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.v03_omics_benchmark import (  # noqa: E402
    aggregate_evidence, build_kegg_index, mapping_rows,
)


class FakeMetabolite:
    def __init__(self, identifier: str, annotation: dict[str, object]) -> None:
        self.id = identifier
        self.annotation = annotation


class FakeModel:
    def __init__(self, metabolites: list[FakeMetabolite]) -> None:
        self.metabolites = metabolites


class V03OmicsBenchmarkUnitTests(unittest.TestCase):
    def test_exact_kegg_index_and_best_level_aggregation(self) -> None:
        model = FakeModel([
            FakeMetabolite("a[c]", {"kegg.compound": "C00001"}),
            FakeMetabolite("a[m]", {"kegg.compound": ["C00001", "C00002"]}),
            FakeMetabolite("ignored[c]", {"kegg.glycan": "G00001"}),
        ])
        self.assertEqual(build_kegg_index(model), {
            "C00001": ["a[c]", "a[m]"], "C00002": ["a[m]"],
        })
        evidence = aggregate_evidence([
            {"feature_id": "F1", "kegg_compound_id": "C00001", "level": "level2"},
            {"feature_id": "F2", "kegg_compound_id": "C00001", "level": "level1"},
            {"feature_id": "F3", "kegg_compound_id": "C00003", "level": "level2"},
        ])
        self.assertEqual(evidence["C00001"]["best_identification_level"], "level1")
        self.assertEqual(evidence["C00001"]["feature_count"], 2)
        indexes = {"full": build_kegg_index(model), "simulation_ready": {}, "high_confidence": {}}
        rows = mapping_rows(evidence, indexes)
        by_id = {row["kegg_compound_id"]: row for row in rows}
        self.assertEqual(by_id["C00001"]["full_match"], "true")
        self.assertEqual(by_id["C00003"]["full_match"], "false")
        self.assertIn("does not establish", by_id["C00001"]["interpretation"])


class V03OmicsBenchmarkGeneratedTests(unittest.TestCase):
    def test_v02_baseline_is_frozen_and_nonregression_thresholds_match(self) -> None:
        path = REPO_ROOT / "reports/hx308-v03-omics-benchmark/v02_baseline_summary.json"
        baseline = json.loads(path.read_text(encoding="utf-8"))
        simulation = baseline["layers"]["simulation_ready"]
        self.assertEqual(baseline["comparison_status"], "V02_BASELINE_FROZEN_V03_NOT_YET_BUILT")
        self.assertEqual(simulation["candidate_compounds"], 425)
        self.assertEqual(simulation["matched_compounds"], 200)
        self.assertAlmostEqual(simulation["exact_identity_coverage"], 200 / 425)
        thresholds = baseline["v03_acceptance_thresholds"]
        self.assertEqual(thresholds["minimum_simulation_ready_exact_kegg_compound_matches"], 200)
        self.assertEqual(
            thresholds["minimum_simulation_ready_memote_total_score"],
            simulation["memote_total_score"],
        )
        self.assertEqual(
            baseline["v02_functional_qa"]["simulation_ready_task_status_counts"]["PASS"],
            17,
        )


if __name__ == "__main__":
    unittest.main()
