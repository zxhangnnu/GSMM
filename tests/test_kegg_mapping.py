from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.kegg_mapping import map_gene_kos, read_links, summarize_mappings  # noqa: E402


class KeggMappingTests(unittest.TestCase):
    def test_links_and_reference_pathway_filter(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "links.tsv"
            path.write_text(
                "ko:K00001\tpath:map00010\nko:K00001\tpath:ko00010\n",
                encoding="utf-8",
            )
            self.assertEqual(read_links(path, target_prefix="path:map"), {"K00001": {"map00010"}})

    def test_mapping_summary(self) -> None:
        rows = map_gene_kos(
            [("A1", "K00001", "test_source")],
            {"K00001": {"R00001"}}, {"K00001": {"1.1.1.1"}},
            {"K00001": {"M00001"}}, {"K00001": {"map00010"}},
            {"R00001": "reaction"}, {"M00001": "module"}, {"map00010": "pathway"},
        )
        summary = summarize_mappings(rows)
        self.assertEqual(summary["genes_with_reaction_link"], 1)
        self.assertEqual(summary["unique_reaction_ids"], 1)
        self.assertEqual(rows[0]["reaction_names"], "R00001|reaction")
        self.assertEqual(rows[0]["ko_source"], "test_source")



if __name__ == "__main__":
    unittest.main()
