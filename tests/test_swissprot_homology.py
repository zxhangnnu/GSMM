from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.swissprot_homology import best_hits, evidence_class  # noqa: E402


class SwissProtHomologyTests(unittest.TestCase):
    def test_flags_local_high_identity_hit_as_partial(self) -> None:
        hit = {"pident": "99", "length": "450", "qcovhsp": "22", "scovhsp": "99"}
        self.assertEqual(evidence_class(hit), "partial_fragment_or_fusion_candidate")

    def test_keeps_remote_full_length_hits_separate_from_fragments(self) -> None:
        hit = {"pident": "32", "length": "4000", "qcovhsp": "94", "scovhsp": "94"}
        self.assertEqual(evidence_class(hit), "remote_full_length_candidate")

    def test_selects_highest_bitscore_and_parses_accession(self) -> None:
        base = {
            "qseqid": "A1", "sseqid": "sp|P12345|NAME", "pident": "50", "length": "100",
            "mismatch": "0", "gapopen": "0", "qstart": "1", "qend": "100",
            "sstart": "1", "send": "100", "evalue": "1e-20", "bitscore": "90",
            "qlen": "100", "slen": "100", "qcovhsp": "100", "scovhsp": "100",
            "stitle": "sp|P12345|NAME reviewed protein",
        }
        other = {**base, "sseqid": "sp|Q99999|OTHER", "bitscore": "80"}
        row = best_hits([other, base])[0]
        self.assertEqual(row["swissprot_accession"], "P12345")


if __name__ == "__main__":
    unittest.main()
