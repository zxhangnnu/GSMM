from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.intake.genome_audit import (  # noqa: E402
    nx_stats,
    parse_attributes,
    read_fasta,
    reconstruct_cds,
    reverse_complement,
    translate,
)


class GenomeAuditTests(unittest.TestCase):
    def test_fasta_parser_and_duplicates(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "test.fa"
            path.write_text(">a first\nATG\nAAA\n>b\nTTT\n", encoding="utf-8")
            records, descriptions, duplicates = read_fasta(path)
        self.assertEqual(records, {"a": "ATGAAA", "b": "TTT"})
        self.assertEqual(descriptions["a"], "a first")
        self.assertEqual(duplicates, [])

    def test_nx_stats(self) -> None:
        self.assertEqual(nx_stats([8, 4, 3, 1], 0.5), (8, 1))
        self.assertEqual(nx_stats([8, 4, 3, 1], 0.9), (3, 3))

    def test_attribute_parser(self) -> None:
        self.assertEqual(parse_attributes("ID=A1;Parent=P1;"), {"ID": "A1", "Parent": "P1"})

    def test_reverse_complement_and_translation(self) -> None:
        self.assertEqual(reverse_complement("ATGC"), "GCAT")
        self.assertEqual(translate("ATGAAATAA"), "MK*")

    def test_reconstruct_negative_strand_cds(self) -> None:
        genome = {"c": "TTACAT"}
        segments = [{"sequence_id": "c", "start": 1, "end": 6, "strand": "-"}]
        self.assertEqual(reconstruct_cds(genome, segments), "ATGTAA")


if __name__ == "__main__":
    unittest.main()
