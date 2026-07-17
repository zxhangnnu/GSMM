from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.lipid_homology import classify_hit, normalized_gene_family  # noqa: E402


class LipidHomologyTests(unittest.TestCase):
    def test_normalizes_species_prefix_partial_and_copy_suffix(self) -> None:
        self.assertEqual(normalized_gene_family("Sa_Δ5DES-1 (partial)"), "Δ5DES")
        self.assertEqual(normalized_gene_family("Ssa_D8DES"), "Δ8DES")

    def test_flags_partial_or_fusion_without_discarding(self) -> None:
        hit = {"pident": "45", "length": "200", "qcovhsp": "20", "scovhsp": "80"}
        self.assertEqual(classify_hit(hit), "partial_fragment_or_fusion_candidate")


if __name__ == "__main__":
    unittest.main()
