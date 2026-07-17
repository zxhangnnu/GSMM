from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.evidence import clean_cell, normalize_row, read_annotation_rows  # noqa: E402


class AnnotationEvidenceTests(unittest.TestCase):
    def test_clean_cell(self) -> None:
        self.assertEqual(clean_cell("{K00001}"), "K00001")
        self.assertEqual(clean_cell("{NA}"), "")

    def test_normalize_identifiers_and_exclusion(self) -> None:
        row = {key: "" for key in (
            "Gene_id", "Locus", "nr", "SwissProt", "KEGG", "KOG", "TCDB", "GO",
            "PHI", "DFVF", "P450", "Secretory_Protein", "CAZy", "Pfam",
        )}
        row.update({
            "Gene_id": "A1", "nr": "XP_1; enzyme", "SwissProt": "P12345; enzyme",
            "KEGG": "abc:g1; K00001 K00002", "TCDB": "gnl|TC-DB|Q12345; 1.A.1; carrier",
            "GO": "GO:0000001; x GO:0000001; x", "Pfam": "PF00001:x",
        })
        result = normalize_row(row, {"A1"})
        self.assertEqual(result["ko_ids"], "K00001;K00002")
        self.assertEqual(result["go_ids"], "GO:0000001")
        self.assertEqual(result["pfam_ids"], "PF00001")
        self.assertEqual(result["tcdb_accession"], "Q12345")
        self.assertEqual(result["annotation_evidence_tier"], "excluded")

    def test_rejects_unexpected_header(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.tsv"
            path.write_text("a\tb\nsummary\t1\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                read_annotation_rows(path)


if __name__ == "__main__":
    unittest.main()
