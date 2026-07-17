from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.ko_consensus import merge_evidence, summarize  # noqa: E402


class KoConsensusTests(unittest.TestCase):
    def test_consolidates_sources_and_retains_conflicts(self) -> None:
        supplier = {
            ("A1", "K00001"): {"sources": "old;new", "gene_level_relationship": "concordant"},
            ("A2", "K00002"): {"sources": "new", "gene_level_relationship": "enhanced_only"},
        }
        kofam = {
            ("A1", "K00001"): {"threshold": "100", "score": "120", "score_to_threshold": "1.2", "e_value": "1e-20"},
            ("A2", "K00003"): {"threshold": "100", "score": "110", "score_to_threshold": "1.1", "e_value": "1e-10"},
        }
        rows = merge_evidence(supplier, kofam, set())
        statuses = {(row["gene_id"], row["ko_id"]): row["evidence_status"] for row in rows}
        self.assertEqual(statuses[("A1", "K00001")], "cross_source_supported")
        self.assertEqual(statuses[("A2", "K00002")], "supplier_only_unconfirmed_by_kofam")
        self.assertEqual(statuses[("A2", "K00003")], "kofam_only")
        self.assertEqual(summarize(rows)["genes_with_supplier_kofam_set_difference"], 1)


if __name__ == "__main__":
    unittest.main()
