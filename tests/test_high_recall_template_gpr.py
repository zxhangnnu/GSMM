import csv
import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.expanded_acceptance import gpr_to_dnf_branches  # noqa: E402


LEDGER = ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger.tsv"
REPORT = ROOT / "reports/hx308-gpr/high-recall-template/summary.json"


def rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class HighRecallTemplateGPRTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not LEDGER.exists():
            raise unittest.SkipTest("High-recall template ledger not generated")
        cls.ledger = rows(LEDGER)
        cls.summary = json.loads(REPORT.read_text(encoding="utf-8"))

    def test_three_model_ledger_and_source_counts(self):
        self.assertEqual(len(self.ledger), 5474)
        self.assertEqual({row["template_model"] for row in self.ledger}, {"iVS1191", "iCS1079", "iCY1170_DHA"})
        self.assertEqual(self.summary["source_candidate_rows"], 22655)
        self.assertEqual(self.summary["source_candidate_unique_genes"], 1452)
        self.assertEqual(self.summary["full_KO_unique_genes"], 5473)

    def test_confidence_two_is_a_valid_noncurated_draft(self):
        confidence_two = [row for row in self.ledger if row["confidence"] == "2" and row["draft_gpr"]]
        self.assertTrue(confidence_two)
        self.assertTrue(any(row["curated_flag"] == "false" for row in confidence_two))
        self.assertTrue(all(row["review_status"].startswith("draft_") for row in confidence_two))

    def test_full_KO_union_adds_genes_beyond_original_candidate_ledger(self):
        source_genes = {
            row["hx_gene_id"] for row in rows(
                ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv"
            )
        }
        draft_genes = {
            gene for row in self.ledger for gene in row["draft_gene_ids"].split(";") if gene
        }
        self.assertGreater(len(draft_genes - source_genes), 0)
        self.assertEqual(len(draft_genes), self.summary["unique_HX_genes_in_draft_GPRs"])

    def test_incomplete_complexes_are_not_falsely_activated(self):
        incomplete = [row for row in self.ledger if row["gpr_completeness"] == "incomplete_GPR"]
        self.assertTrue(incomplete)
        for row in incomplete:
            self.assertEqual(row["draft_gpr"], "")
            self.assertTrue(row["mapped_template_leaves"])
            self.assertTrue(row["missing_template_leaves"])
            self.assertEqual(row["simulation_active_recommendation"], "inactive_incomplete_GPR")

    def test_nonlipid_complete_AND_branches_preserve_template_leaf_count(self):
        for row in self.ledger:
            if row["manual_lipid_override"] == "true" or not row["draft_gpr"] or not row["template_gpr"]:
                continue
            profile = row["template_boolean_profile"].split(":", 1)[0]
            if profile not in {"and_only", "mixed"}:
                continue
            template_sizes = {len(branch) for branch in gpr_to_dnf_branches(row["template_gpr"])}
            for branch in gpr_to_dnf_branches(row["draft_gpr"]):
                self.assertIn(len(branch), template_sizes, row["template_reaction_id"])

    def test_all_114_manual_lipid_rules_exactly_override_iVS(self):
        overrides = {
            row["reaction_id"]: row["accepted_gpr"] for row in rows(
                ROOT / "config/hx308_stage1_lipid_overrides.tsv"
            ) if row["acceptance_state"] == "accepted"
        }
        self.assertEqual(len(overrides), 114)
        ledger_lipid = {
            row["template_reaction_id"]: row for row in self.ledger
            if row["manual_lipid_override"] == "true"
        }
        self.assertEqual(set(ledger_lipid), set(overrides))
        for reaction, gpr in overrides.items():
            self.assertEqual(ledger_lipid[reaction]["draft_gpr"], gpr)
            self.assertEqual(ledger_lipid[reaction]["confidence"], "4")

    def test_multifunctional_parent_genes_can_map_to_multiple_reactions(self):
        reaction_counts = {}
        for row in self.ledger:
            for gene in row["draft_gene_ids"].split(";"):
                if gene:
                    reaction_counts.setdefault(gene, set()).add((row["template_model"], row["template_reaction_id"]))
        self.assertTrue(any(len(reactions) >= 10 for reactions in reaction_counts.values()))

    def test_all_draft_rules_use_HX_parent_gene_ids(self):
        for row in self.ledger:
            if not row["draft_gpr"]:
                continue
            tokens = set(re.findall(r"[A-Za-z0-9_.:-]+", row["draft_gpr"])) - {"and", "or"}
            self.assertTrue(all(re.fullmatch(r"A\d+", token) for token in tokens))


if __name__ == "__main__":
    unittest.main()
