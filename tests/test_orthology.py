from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.orthology import (  # noqa: E402
    build_priority_evidence_rows,
    compare_ko_assignments,
    extract_ko_assignments,
    read_emapper_annotations,
    read_fasta_lengths,
    select_best_diamond_seed_hits,
    summarize_emapper,
)


class OrthologyTests(unittest.TestCase):
    def test_reads_fasta_and_emapper_and_extracts_lipid_priority(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            proteins = root / "proteins.faa"
            annotations = root / "x.emapper.annotations"
            proteins.write_text(">A1\nMAAA\n>A2 description\nMMMMM\n", encoding="utf-8")
            annotations.write_text(
                "## eggNOG-mapper\n"
                "#query\tseed_ortholog\tmax_annot_lvl\tDescription\tPreferred_name\tKEGG_ko\tEC\tPFAMs\n"
                "A1\tseed\tEukaryota\tfatty acid desaturase\tdes\tko:K00001\t1.2.3.4\tPF00173\n",
                encoding="utf-8",
            )
            lengths = read_fasta_lengths(proteins)
            rows = read_emapper_annotations(annotations)
            summary, lipid = summarize_emapper(lengths, rows)
        self.assertEqual(lengths, {"A1": 4, "A2": 5})
        self.assertEqual(summary["input_proteins"], 2)
        self.assertEqual(summary["queries_without_eggnog_annotation_record"], 1)
        self.assertEqual(summary["genes_with_eggnog_ko"], 1)
        self.assertEqual(extract_ko_assignments(rows), {"A1": {"K00001"}})
        self.assertEqual(lipid[0]["gene_id"], "A1")

    def test_rejects_duplicate_fasta_ids(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "x.faa"
            path.write_text(">A1\nM\n>A1\nM\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                read_fasta_lengths(path)

    def test_selects_highest_bitscore_seed_hit(self) -> None:
        fields = ["A1", "seed_low", "40", "100", "0", "0", "1", "100", "1", "100", "1e-10", "80", "100", "100"]
        higher = [*fields]
        higher[1] = "seed_high"
        higher[10] = "1e-20"
        higher[11] = "120"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hits.tsv"
            path.write_text("\t".join(fields) + "\n" + "\t".join(higher) + "\n", encoding="utf-8")
            rows = select_best_diamond_seed_hits(path)
        self.assertEqual(rows[0]["seed_ortholog"], "seed_high")

    def test_compares_ko_sets_without_overwriting_conflicts(self) -> None:
        rows = compare_ko_assignments(
            {"A1": {"K00001", "K00002"}, "A2": {"K00003"}},
            {"A1": {"K00001"}, "A2": {"K00004"}, "A3": {"K00005"}},
        )
        by_gene = {row["gene_id"]: row for row in rows}
        self.assertEqual(by_gene["A1"]["comparison_class"], "partial_concordance")
        self.assertEqual(by_gene["A2"]["comparison_class"], "disjoint_conflict")
        self.assertEqual(by_gene["A3"]["comparison_class"], "consensus_only_gene")

    def test_priority_evidence_keeps_no_seed_hit(self) -> None:
        annotations = [{
            "query": "A1", "seed_ortholog": "seed", "max_annot_lvl": "Eukaryota",
            "Description": "enzyme", "Preferred_name": "x", "KEGG_ko": "ko:K00001",
            "EC": "-", "PFAMs": "PF00001",
        }]
        priority = [
            {"gene_id": "A1", "priority_family": "PUFA"},
            {"gene_id": "A2", "priority_family": "TAG"},
        ]
        result = build_priority_evidence_rows({"A1": 10, "A2": 20}, annotations, priority)
        self.assertEqual(result[0]["eggnog_ko_ids"], "K00001")
        self.assertEqual(result[1]["eggnog_record_status"], "no_seed_hit")


if __name__ == "__main__":
    unittest.main()
