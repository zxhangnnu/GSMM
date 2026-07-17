import csv
import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.expanded_acceptance import gpr_to_dnf_branches  # noqa: E402


DECISIONS = ROOT / "config/comprehensive_scaffold_gpr_decisions.tsv"
REPORT = ROOT / "reports/hx308-gpr/comprehensive-scaffold"


def read_tsv(path: Path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class ComprehensiveScaffoldGPRTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not DECISIONS.exists():
            raise unittest.SkipTest("Comprehensive scaffold GPR outputs are not generated")
        cls.decisions = read_tsv(DECISIONS)
        cls.summary = json.loads((REPORT / "summary.json").read_text(encoding="utf-8"))

    def test_all_15_interpro_proposals_have_explicit_reaction_verdicts(self):
        manual = read_tsv(ROOT / "config/hx308_interpro_rescue_manual_adjudications.tsv")
        self.assertEqual(len(manual), 15)
        self.assertTrue(all(row["reaction_level_reason"] for row in manual))
        self.assertTrue(all(row["verdict"] == "accepted" for row in manual))
        decisions = {row["reaction_id"]: row for row in self.decisions}
        self.assertTrue(set(row["reaction_id"] for row in manual) <= set(decisions))
        self.assertTrue(all(
            decisions[row["reaction_id"]]["decision_source"]
            == "manual_reaction_adjudication_of_InterPro_rescue_proposal"
            for row in manual
        ))

    def test_expanded_supported_branches_are_never_lost(self):
        expanded = read_tsv(ROOT / "config/hx308_stage1_expanded_gpr_decisions.tsv")
        comprehensive = {row["reaction_id"]: row for row in self.decisions}
        for row in expanded:
            self.assertIn(row["reaction_id"], comprehensive)
            old = set(gpr_to_dnf_branches(row["proposed_gpr"]))
            new = set(gpr_to_dnf_branches(comprehensive[row["reaction_id"]]["proposed_gpr"]))
            self.assertTrue(old <= new, row["reaction_id"])

    def test_frozen_lipid_decisions_do_not_enter_non_lipid_layer(self):
        lipid = read_tsv(ROOT / "config/hx308_stage1_lipid_overrides.tsv")
        lipid_reactions = {row["reaction_id"] for row in lipid}
        comprehensive = {row["reaction_id"] for row in self.decisions}
        self.assertTrue(lipid_reactions.isdisjoint(comprehensive))
        self.assertEqual(len(lipid_reactions), 266)
        self.assertEqual(sum(row["acceptance_state"] == "accepted" for row in lipid), 114)

    def test_each_automatic_leaf_has_independent_support_and_compartment(self):
        leaf = read_tsv(REPORT / "leaf_evidence_audit.tsv")
        accepted = [row for row in leaf if row["accepted_for_leaf"] == "true"]
        self.assertTrue(accepted)
        self.assertTrue(all(int(row["independent_evidence_count"]) >= 1 for row in accepted))
        self.assertTrue(all(not row["hard_exclusion"] for row in accepted))
        self.assertTrue(all(
            row["localization_gate"] == "cytosolic_no_strong_conflict"
            or row["localization_gate"].startswith("positive_")
            or row["localization_gate"] == "extracellular_plus_signal_peptide"
            for row in accepted
        ))

    def test_gene_model_risk_does_not_block_gsmm_but_blocks_enzyme_constraint(self):
        readiness = read_tsv(REPORT / "gene_enzyme_constraint_readiness.tsv")
        risky = [row for row in readiness if row["gene_model_risk"]]
        self.assertTrue(risky)
        self.assertTrue(all(row["gpr_accepted"] == "true" for row in risky))
        self.assertTrue(all(row["enzyme_constraint_ready"] == "false" for row in risky))
        by_gene = {row["gene_id"]: row for row in readiness}
        for gene in {"A7551", "A8622", "A6449"}:
            self.assertIn(gene, by_gene)
            self.assertEqual(by_gene[gene]["enzyme_constraint_ready"], "false")

    def test_explicitly_excluded_A6800_never_enters_a_rule(self):
        all_genes = {
            gene for row in self.decisions for gene in re.findall(r"\bA\d+\b", row["proposed_gpr"])
        }
        self.assertNotIn("A6800", all_genes)

    def test_all_1250_previously_unresolved_scaffold_genes_are_accounted_for(self):
        rows = read_tsv(REPORT / "reference_scaffold_1250_gene_audit.tsv")
        self.assertEqual(len(rows), 1250)
        self.assertEqual(len({row["gene_id"] for row in rows}), 1250)
        self.assertTrue(all(row["comprehensive_status"] in {
            "accepted_in_comprehensive_scaffold",
            "unresolved_after_leaf_level_adjudication",
            "unresolved_no_iVS_leaf_resolved_mapping",
        } for row in rows))
        self.assertTrue(all(
            row["comprehensive_accepted_reactions"] or row["unresolved_reasons"]
            for row in rows
        ))

    def test_distinct_AND_template_leaves_are_not_collapsed_to_one_gene(self):
        decisions = {row["reaction_id"]: row for row in self.decisions}
        # AUR0017 contains five original pyruvate-dehydrogenase complex leaves;
        # two share the same KO candidate set. Every retained HX branch must
        # still have five distinct genes.
        branches = gpr_to_dnf_branches(decisions["AUR0017"]["proposed_gpr"])
        self.assertTrue(branches)
        self.assertTrue(all(len(branch) == 5 for branch in branches))

    def test_summary_and_structural_build_are_current(self):
        self.assertEqual(self.summary["comprehensive_accepted_reactions"], len(self.decisions))
        self.assertGreater(self.summary["new_reactions_beyond_expanded"], 0)
        card = json.loads((
            ROOT / "data/processed/hx308/model/stage1_comprehensive_scaffold_v3/model_card.json"
        ).read_text(encoding="utf-8"))
        provenance = json.loads((
            ROOT / "data/processed/hx308/model/stage1_comprehensive_scaffold_v3/build_provenance.json"
        ).read_text(encoding="utf-8"))
        self.assertEqual(card["structural_qa"], "PASS")
        self.assertEqual(card["accepted_gpr_reaction_count"], len(self.decisions) + 114)
        import hashlib
        digest = hashlib.sha256(DECISIONS.read_bytes()).hexdigest()
        self.assertEqual(provenance["inputs"]["accepted_decisions"], digest)


if __name__ == "__main__":
    unittest.main()
