import csv
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger.tsv"
EXTENDED = ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger_orthofinder.tsv"
EVIDENCE = ROOT / "data/processed/hx308/gpr/orthofinder_template_gpr_evidence.tsv"
REPORT = ROOT / "reports/hx308-gpr/orthofinder-rescue/summary.json"


def read_tsv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class OrthoFinderGPRRescueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EXTENDED.exists():
            raise unittest.SkipTest("OrthoFinder GPR rescue not generated")
        cls.base = read_tsv(BASE)
        cls.extended = read_tsv(EXTENDED)
        cls.evidence = read_tsv(EVIDENCE)
        cls.summary = json.loads(REPORT.read_text(encoding="utf-8"))

    def test_run_version_and_orthogroup_counts(self):
        manifest = json.loads((
            ROOT / "data/processed/hx308/orthology/orthofinder3.1.5_hx308_aurli1/run_manifest.json"
        ).read_text(encoding="utf-8"))
        self.assertEqual(manifest["tool"], "OrthoFinder 3.1.5")
        self.assertEqual(manifest["source_commit"], "0b19747bd6f4e8f7a35d0d7ef6454eeca9bf159d")
        self.assertEqual(self.summary["orthofinder_result"]["orthogroups"], 8325)
        self.assertEqual(self.summary["orthofinder_result"]["orthogroups_with_both_species"], 8024)

    def test_baseline_is_preserved_and_extended_is_separate(self):
        self.assertEqual(len(self.base), 5474)
        self.assertEqual(len(self.extended), len(self.base))
        self.assertNotEqual(BASE, EXTENDED)
        base_keys = [(row["template_model"], row["template_reaction_id"]) for row in self.base]
        extended_keys = [(row["template_model"], row["template_reaction_id"]) for row in self.extended]
        self.assertEqual(base_keys, extended_keys)

    def test_quantified_gene_increment_is_reproducible(self):
        base_genes = {gene for row in self.base for gene in row["draft_gene_ids"].split(";") if gene}
        extended_genes = {gene for row in self.extended for gene in row["draft_gene_ids"].split(";") if gene}
        self.assertEqual(len(base_genes), 1644)
        self.assertEqual(len(extended_genes), self.summary["extended_high_recall_genes"])
        self.assertEqual(extended_genes - base_genes, set(self.summary["new_high_recall_gene_ids"]))
        self.assertEqual(len(extended_genes - base_genes), 13)
        self.assertEqual(self.summary["baseline_reaction_clusters_with_draft_GPR"], 2347)
        self.assertEqual(self.summary["extended_reaction_clusters_with_draft_GPR"], 2349)
        self.assertEqual(self.summary["new_reaction_clusters_with_draft_GPR"], 2)
        self.assertEqual(self.summary["changed_reaction_clusters"], 113)

    def test_direct_integration_is_limited_to_small_single_or_isoenzyme_groups(self):
        eligible = [row for row in self.evidence if row["draft_eligible"] == "true"]
        self.assertTrue(eligible)
        self.assertTrue(all(int(row["aurli1_group_size"]) <= 5 for row in eligible))
        self.assertTrue(all(int(row["hx308_group_size"]) <= 5 for row in eligible))
        self.assertTrue(all(row["template_boolean_profile"].split(":", 1)[0] in {"single", "or_only"} for row in eligible))
        self.assertTrue(all(row["curated_flag"] == "false" for row in eligible))

    def test_complex_evidence_does_not_rewrite_AND_rules(self):
        base = {(row["template_model"], row["template_reaction_id"]): row for row in self.base}
        extended = {(row["template_model"], row["template_reaction_id"]): row for row in self.extended}
        complex_keys = {
            (row["template_model"], row["template_reaction_id"])
            for row in self.evidence
            if row["integration_action"] == "complex_leaf_evidence_only_preserve_AND_AST"
        }
        self.assertTrue(complex_keys)
        self.assertTrue(all(base[key]["draft_gpr"] == extended[key]["draft_gpr"] for key in complex_keys))

    def test_manual_lipid_rules_are_unchanged(self):
        base = {(row["template_model"], row["template_reaction_id"]): row for row in self.base}
        extended = {(row["template_model"], row["template_reaction_id"]): row for row in self.extended}
        lipid_keys = {key for key, row in base.items() if row["manual_lipid_override"] == "true"}
        self.assertEqual(len(lipid_keys), 114)
        self.assertTrue(all(base[key]["draft_gpr"] == extended[key]["draft_gpr"] for key in lipid_keys))


if __name__ == "__main__":
    unittest.main()
