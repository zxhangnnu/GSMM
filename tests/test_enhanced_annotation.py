from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.enhanced_table import audit_and_merge, relationship  # noqa: E402


class EnhancedAnnotationTests(unittest.TestCase):
    def test_relationships(self) -> None:
        self.assertEqual(relationship(set(), {"K00001"}), "enhanced_only")
        self.assertEqual(relationship({"K00001"}, {"K00001", "K00002"}), "enhanced_extends_legacy")
        self.assertEqual(relationship({"K00001"}, {"K00002"}), "disjoint_conflict")

    def test_coordinate_audit_and_pair_sources(self) -> None:
        rows = [{
            "GeneID": "A1", "Gene_name": "A1", "chromosome": "c", "strand": "+",
            "start": "1", "end": "3", "length": "3", "GO:BiologicalProcess": "-",
            "GO:CellularComponent": "-", "GO:MolecularFunction": "-",
            "KEGG_Ortholog": "K00001 x", "KEGG_Map": "-", "KOG_Annotation": "-",
            "NR_Annotation": "-", "Swissprot_Annotation": "-",
        }]
        pairs, summary = audit_and_merge(rows, {"A1": ("c", "+", 1, 3)}, {"A1": {"K00002"}}, set())
        self.assertEqual(summary["coordinate_mismatch_count"], 0)
        self.assertEqual(summary["gene_level_relationships"], {"disjoint_conflict": 1})
        self.assertEqual({row["ko_id"] for row in pairs}, {"K00001", "K00002"})


if __name__ == "__main__":
    unittest.main()
