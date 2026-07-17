from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.kofam_results import compare_hits, read_accepted_kofam_hits, summarize  # noqa: E402


class KofamResultTests(unittest.TestCase):
    def test_accepts_only_adaptive_threshold_hits(self) -> None:
        content = (
            "# gene name\tKO\tthrshld\tscore\tE-value\tKO definition\n"
            "#\t---------\t------\t-------\t------\t---------\t-------------\n"
            "*\tA1\tK00001\t100.00\t120.0\t1e-20\t\"accepted\"\n"
            "\tA2\tK00002\t100.00\t90.0\t1e-10\t\"below\"\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "detail.tsv"
            path.write_text(content, encoding="utf-8")
            hits = read_accepted_kofam_hits(path)
        self.assertEqual([(hit["gene_id"], hit["ko_id"]) for hit in hits], [("A1", "K00001")])

    def test_comparison_and_summary(self) -> None:
        hits = [
            {"gene_id": "A1", "ko_id": "K00001", "threshold": "100", "score": "120",
             "e_value": "1e-20", "ko_definition": "x"},
            {"gene_id": "A2", "ko_id": "K00002", "threshold": "100", "score": "110",
             "e_value": "1e-10", "ko_definition": "y"},
        ]
        supplier = {"A1": {"K00001"}, "A2": {"K99999"}}
        rows = compare_hits(hits, supplier, {"A2"})
        self.assertEqual(rows[0]["comparison"], "concordant")
        self.assertEqual(rows[1]["comparison"], "excluded_from_gpr")
        self.assertEqual(summarize(rows, supplier)["excluded_gene_hits"], 1)


if __name__ == "__main__":
    unittest.main()
