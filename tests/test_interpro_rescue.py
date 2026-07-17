import csv
import json
import tempfile
import unittest
from pathlib import Path

from gsmm.annotation.interpro_rescue import (
    classify_description,
    compact_interpro_tsv,
    reaction_domain_match,
)


ROOT = Path(__file__).resolve().parents[1]


class InterProRescueTests(unittest.TestCase):
    def test_regulatory_protein_kinase_is_not_metabolic_by_domain_alone(self):
        self.assertEqual(classify_description("Serine/threonine-protein kinase domain"), set())

    def test_transporter_and_specific_enzyme_are_discovery_classes(self):
        self.assertEqual(classify_description("ABC transporter-like ATP-binding domain"), {"transport"})
        self.assertEqual(classify_description("Adenylosuccinate lyase"), {"catalytic"})

    def test_reaction_domain_match_requires_class_and_specificity(self):
        passed, reason = reaction_domain_match("Adenylosuccinate lyase", ["Adenylosuccinate lyase family"])
        self.assertTrue(passed)
        self.assertIn("adenylosuccinate", reason)
        passed, _ = reaction_domain_match("Adenylosuccinate lyase", ["Carbon-carbon lyase superfamily"])
        self.assertFalse(passed)

    def test_compaction_includes_no_hit_genes_and_filters_pathways(self):
        values = [
            "A0001", "md5", "300", "Pfam", "PF00001", "Adenylosuccinate lyase", "1", "200",
            "1e-50", "T", "16-07-2026", "IPR000001", "Adenylosuccinate lyase family",
            "GO:0004018", "MetaCyc:PWY-1|Reactome:R-HSA-1",
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ipr.tsv"
            with path.open("w", encoding="utf-8", newline="") as handle:
                csv.writer(handle, delimiter="\t", lineterminator="\n").writerow(values)
            rows = compact_interpro_tsv(path, {"A0001", "A0002"})
        by_gene = {row["gene_id"]: row for row in rows}
        self.assertEqual(by_gene["A0001"]["metacyc_pathways"], "MetaCyc:PWY-1")
        self.assertEqual(by_gene["A0001"]["interpro_catalytic_candidate"], "true")
        self.assertEqual(by_gene["A0002"]["match_rows"], "0")


class HX308InterProRescueOutputTests(unittest.TestCase):
    def setUp(self):
        self.report = ROOT / "reports/hx308-gpr/interpro-rescue"
        if not (self.report / "summary.json").exists():
            self.skipTest("HX-308 InterPro rescue outputs have not been generated")

    def test_full_proteome_and_full_ko_external_counts(self):
        summary = json.loads((self.report / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["interpro_gene_summary"]["rows"], 9326)
        self.assertEqual(summary["reference_external_chemistry"]["full_ko_union_genes_with_external_kegg_reaction"], 759)
        self.assertEqual(summary["reference_external_chemistry"]["full_ko_union_unique_external_kegg_reactions"], 981)

    def test_external_full_ko_reactions_are_absent_from_all_three_templates(self):
        reference_reactions = set()
        with (ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv").open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                reference_reactions.update(item for item in row["kegg_reaction_ids"].split(";") if item)
        with (self.report / "full_ko_reference_external_reaction_candidates.tsv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 759)
        outside = {
            item for row in rows
            for item in row["full_ko_kegg_reactions_outside_all_references"].split(";") if item
        }
        self.assertTrue(outside.isdisjoint(reference_reactions))
        self.assertEqual(len(outside), 981)

    def test_interpro_never_self_accepts_and_lipid_is_untouched(self):
        accepted = ROOT / "config/hx308_stage1_interpro_incremental_gpr_decisions.tsv"
        with accepted.open(newline="", encoding="utf-8") as handle:
            self.assertEqual(list(csv.DictReader(handle, delimiter="\t")), [])
        with (self.report / "interpro_incremental_proposals.tsv").open(newline="", encoding="utf-8") as handle:
            proposals = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(proposals)
        self.assertTrue(all(row["acceptance_state"] == "proposed_B_supported_pending_manual_review" for row in proposals))
        lipid_reactions = set()
        with (ROOT / "reports/hx308-gpr/expanded-b-supported/reaction_gate_audit.tsv").open(newline="", encoding="utf-8") as handle:
            lipid_reactions.update(row["reaction_id"] for row in csv.DictReader(handle, delimiter="\t") if row["lipid_manual_gate"] == "true")
        self.assertTrue({row["reaction_id"] for row in proposals}.isdisjoint(lipid_reactions))

    def test_enzyme_constraint_readiness_is_explicit(self):
        with (self.report / "metabolic_candidate_universe.tsv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(rows)
        self.assertTrue(all(row["sequence_mw_readiness"] for row in rows))
        self.assertTrue(all(row["gpr_readiness"] for row in rows))
        self.assertTrue(all(row["compartment_readiness"] for row in rows))
        self.assertTrue(all(row["enzyme_constraint_readiness"] for row in rows))


if __name__ == "__main__":
    unittest.main()
