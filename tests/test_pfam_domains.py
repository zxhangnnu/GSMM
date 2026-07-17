from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.pfam_domains import parse_domtblout, summarize_domains  # noqa: E402


class PfamDomainTests(unittest.TestCase):
    def test_parse_and_sort_architecture(self) -> None:
        content = (
            "# hmmscan domtblout\n"
            "ER PF00001.1 100 A1 - 1000 1e-20 80 0 2 2 1e-10 1e-12 50 0 1 90 700 790 695 795 0.98 enoyl reductase\n"
            "KS PF00002.4 200 A1 - 1000 1e-40 120 0 1 2 1e-30 1e-35 100 0 2 190 10 200 5 205 0.99 ketoacyl synthase\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hits.domtblout"
            path.write_text(content, encoding="utf-8")
            rows = parse_domtblout(path)
        self.assertEqual([row["pfam_name"] for row in rows], ["KS", "ER"])
        self.assertEqual(rows[0]["pfam_accession"], "PF00002")
        summary = summarize_domains(rows, {"A1", "A2"})
        self.assertEqual(summary["target_protein_count"], 2)
        self.assertEqual(summary["proteins_with_pfam_domain"], 1)
        self.assertEqual(summary["architectures"]["A2"], [])


if __name__ == "__main__":
    unittest.main()
