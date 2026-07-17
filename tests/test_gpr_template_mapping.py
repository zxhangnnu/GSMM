import tempfile
import unittest
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.gpr.template_mapping import (
    expand_template_gpr_candidate,
    hx_candidates_for_template_gene,
    reaction_template_status,
    read_hx_ko_consensus,
)


class TestGprTemplateMapping(unittest.TestCase):
    def test_consensus_excludes_disallowed_gene_and_ranks_evidence(self):
        text = (
            "gene_id\tko_id\tsources\tevidence_status\texcluded_from_metabolic_gpr\n"
            "A2\tK00001\tx\tkofam_only\tfalse\n"
            "A1\tK00001\tx\tcross_source_supported\tfalse\n"
            "A3\tK00001\tx\tcross_source_supported\ttrue\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ko.tsv"
            path.write_text(text, encoding="utf-8")
            by_ko, by_gene = read_hx_ko_consensus(path)
        self.assertEqual([row["gene_id"] for row in by_ko["K00001"]], ["A1", "A2"])
        self.assertNotIn("A3", by_gene)

    def test_candidate_expansion_preserves_and_or_logic_and_marks_missing(self):
        records = {
            "T1": {"KEGG Orthology": "K00001", "KEGG name": "one"},
            "T2": {"KEGG Orthology": "K00002", "KEGG name": "two"},
        }
        by_ko = {
            "K00001": [
                {"gene_id": "A1", "sources": "x", "evidence_status": "cross_source_supported"},
                {"gene_id": "A2", "sources": "x", "evidence_status": "kofam_only"},
            ]
        }
        candidates = {gene: hx_candidates_for_template_gene(gene, records, by_ko) for gene in records}
        expanded = expand_template_gpr_candidate("T1 and T2", records, candidates)
        self.assertEqual(expanded, "(A1 or A2) and UNRESOLVED[T2]")
        self.assertEqual(reaction_template_status(set(records), {"T1"}), "partial_template_leaf_mapping")


if __name__ == "__main__":
    unittest.main()
