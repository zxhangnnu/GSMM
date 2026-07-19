from __future__ import annotations

import importlib.util
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.v03_omics_benchmark import (  # noqa: E402
    aggregate_evidence, build_kegg_index, mapping_rows,
    validate_artifact_records, validate_functional_model_hashes,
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

    def test_artifact_manifest_rejects_stale_content(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            artifact = root / "result.json"
            artifact.write_text("{}\n", encoding="utf-8")
            records = {
                artifact.name: {
                    "bytes": artifact.stat().st_size,
                    "sha256": hashlib.sha256(artifact.read_bytes()).hexdigest(),
                }
            }
            validate_artifact_records(root, records)
            artifact.write_text('{"stale": true}\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "stale manifest artifact"):
                validate_artifact_records(root, records)

    def test_candidate_cli_returns_nonzero_on_failed_gates(self) -> None:
        script = REPO_ROOT / "scripts/benchmark_hx308_v03_omics.py"
        spec = importlib.util.spec_from_file_location("v03_benchmark_cli_test", script)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        failed = {
            "comparison_status": "FAIL",
            "layers": {
                "simulation_ready": {
                    "matched_compounds": 199,
                    "candidate_compounds": 425,
                    "memote_total_score": 0.9,
                }
            },
        }
        with (
            mock.patch.object(sys, "argv", [str(script), "--candidate"]),
            mock.patch.object(module, "build_v03_comparison", return_value=failed),
        ):
            self.assertEqual(module.main(), 2)

    def test_functional_qa_rejects_old_model_hash(self) -> None:
        layers = {
            "simulation_ready": {"model_sha256": "current-model-hash"},
        }
        stale = {
            "task_summaries": {
                "simulation_ready": {"model_sha256": "old-model-hash"},
            }
        }
        with self.assertRaisesRegex(ValueError, "Stale functional QA model hash"):
            validate_functional_model_hashes(stale, layers)
        current = {
            "task_summaries": {
                "simulation_ready": {"model_sha256": "current-model-hash"},
            }
        }
        validate_functional_model_hashes(current, layers)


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

    def test_v03_candidate_comparison_passes_every_nonregression_gate(self) -> None:
        path = REPO_ROOT / "reports/hx308-v03-omics-benchmark/v03_candidate_comparison.json"
        if not path.is_file():
            self.skipTest("generated v0.3 candidate comparison is not present")
        comparison = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(comparison["comparison_status"], "PASS")
        self.assertTrue(all(comparison["acceptance_gates"].values()))
        self.assertEqual(
            comparison["simulation_ready_deltas"]["exact_kegg_compound_matches"], 2
        )
        self.assertEqual(comparison["reviewed_identity_decision_count"], 2)
        self.assertEqual(
            comparison["distinct_kegg_compounds_added"], ["C16300", "C16513"]
        )
        self.assertGreaterEqual(
            comparison["simulation_ready_deltas"]["memote_total_score"], 0
        )


if __name__ == "__main__":
    unittest.main()
