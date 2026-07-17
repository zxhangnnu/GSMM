from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.annotation.interpro import protein_architectures, read_interpro_tsv, summarize_interpro  # noqa: E402


class InterProTests(unittest.TestCase):
    def test_parse_summary_and_architecture_order(self) -> None:
        text = (
            "A1\tmd5\t100\tPfam\tPF2\tlate\t50\t80\t1e-9\tT\tdate\tIPR2\ttwo\tGO:2\t-\n"
            "A1\tmd5\t100\tSMART\tSM1\tearly\t5\t20\t-\tT\tdate\t-\t-\t-\t-\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ipr.tsv"
            path.write_text(text, encoding="utf-8")
            rows = read_interpro_tsv(path)
        summary = summarize_interpro(rows, {"A1", "A2"})
        self.assertEqual(summary["proteins_with_any_match"], 1)
        self.assertEqual(summary["proteins_without_any_match"], ["A2"])
        self.assertEqual(summary["unique_interpro_accessions"], 1)
        self.assertEqual([row["signature_accession"] for row in protein_architectures(rows, {"A1"})["A1"]], ["SM1", "PF2"])


if __name__ == "__main__":
    unittest.main()
