from __future__ import annotations

import csv
import json
import unittest
from pathlib import Path

import cobra

from gsmm.model_build.multireference_union import (
    canonical_gpr,
    demote_disabled_formal_gprs,
    model_gpr_coverage,
)


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "reports/hx308-stage1-union"
MODEL_PATH = ROOT / "data/processed/hx308/model/stage1_multireference_union/iHX308_GEM_v0_1_multireference_union_draft.xml"
FULL_MODEL_PATH = ROOT / "data/processed/hx308/model/stage1_multireference_union/iHX308_GEM_v0_1_full_reconstruction_draft.xml"
SIMULATION_MODEL_PATH = ROOT / "data/processed/hx308/model/stage1_multireference_union/iHX308_GEM_v0_1_simulation_ready_draft.xml"


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class MultireferenceUnionTests(unittest.TestCase):
    def test_disabled_repair_gpr_is_demoted_to_candidate_genes(self) -> None:
        model = cobra.Model("candidate_policy")
        reaction = cobra.Reaction("R_DISABLED")
        reaction.bounds = (0.0, 0.0)
        reaction.gene_reaction_rule = "A1117 or A1592 or A1593"
        reaction.annotation.update({
            "hx308.simulation_active": "false",
            "hx308.review_status": "repair_required",
        })
        model.add_reactions([reaction])
        self.assertEqual(demote_disabled_formal_gprs(model), 1)
        self.assertEqual(reaction.gene_reaction_rule, "")
        self.assertEqual(reaction.annotation["hx308.candidate_gene_ids"], ["A1117", "A1592", "A1593"])
        coverage = model_gpr_coverage(model)[0]
        self.assertEqual(coverage["coverage_state"], "disabled_candidate_genes")
        self.assertEqual(coverage["candidate_gene_ids"], "A1117;A1592;A1593")

    @classmethod
    def setUpClass(cls) -> None:
        cls.summary = json.loads((REPORT / "summary.json").read_text(encoding="utf-8"))
        cls.full_summary = json.loads((REPORT / "full_reconstruction_summary.json").read_text(encoding="utf-8"))
        cls.model = cobra.io.read_sbml_model(MODEL_PATH)
        cls.full_model = cobra.io.read_sbml_model(FULL_MODEL_PATH)
        cls.simulation_model = cobra.io.read_sbml_model(SIMULATION_MODEL_PATH)

    def test_all_crosswalk_clusters_are_adjudicated(self) -> None:
        adjudication = rows(REPORT / "cluster_adjudication.tsv")
        self.assertEqual(len(adjudication), 3487)
        self.assertEqual(len({row["reaction_cluster_id"] for row in adjudication}), 3487)
        self.assertTrue(all(row["representative_model"] in {"iVS1191", "iCS1079", "iCY1170_DHA"} for row in adjudication))

    def test_comprehensive_and_lipid_scaffold_rules_are_exact(self) -> None:
        comprehensive = rows(ROOT / "config/comprehensive_scaffold_gpr_decisions.tsv")
        lipid = rows(ROOT / "config/hx308_stage1_lipid_overrides.tsv")
        accepted_comprehensive = [row for row in comprehensive if row["acceptance_state"] == "accepted"]
        accepted_lipid = [row for row in lipid if row["acceptance_state"] == "accepted"]
        self.assertEqual(len(accepted_comprehensive), 646)
        self.assertEqual(len(accepted_lipid), 114)
        for row in accepted_comprehensive:
            self.assertEqual(self.model.reactions.get_by_id(row["reaction_id"]).gene_reaction_rule, row["proposed_gpr"])
        for row in accepted_lipid:
            self.assertEqual(self.model.reactions.get_by_id(row["reaction_id"]).gene_reaction_rule, row["accepted_gpr"])
        self.assertEqual(self.summary["interpro_rescue_policy"]["manually_adjudicated_and_accepted"], 15)
        self.assertEqual(self.summary["interpro_rescue_policy"]["automatically_accepted"], 0)

    def test_union_is_larger_and_has_no_template_genes(self) -> None:
        self.assertEqual(self.summary["base"]["genes"], 473)
        self.assertGreaterEqual(self.summary["union"]["genes"], 570)
        expected_added = (
            self.summary["cluster_action_counts"]["add_balanced_reaction_with_supported_gpr"]
            + self.summary["authoritative_external_patch"]["active_reactions_merged"]
        )
        self.assertEqual(self.summary["added"]["reactions"], expected_added)
        self.assertEqual(self.summary["union"]["reactions"], 2095 + expected_added)
        self.assertFalse(any(gene.id.startswith(("T66", "Aurli1_")) for gene in self.model.genes))

    def test_every_added_internal_reaction_is_balanced_and_new_uptake_is_closed(self) -> None:
        sources = {"iCS1079", "iCY1170_DHA", "authoritative_external_chemistry_patch"}
        added = []
        for reaction in self.model.reactions:
            source = reaction.annotation.get("hx308.union_source_model")
            if isinstance(source, list):
                source = source[0]
            if source in sources:
                added.append(reaction)
        self.assertEqual(len(added), self.summary["added"]["reactions"])
        for reaction in added:
            if reaction.boundary:
                self.assertGreaterEqual(reaction.lower_bound, 0.0)
            else:
                self.assertEqual(reaction.check_mass_balance(), {}, reaction.id)

    def test_only_authoritative_integration_ready_external_patch_is_active(self) -> None:
        external = rows(REPORT / "external_chemistry_candidate_adjudication.tsv")
        reaction_patch = rows(ROOT / "data/processed/hx308/model/external_chemistry_patch/reaction_patch.tsv")
        integration_ready = [row for row in reaction_patch if row["integration_ready"] == "true"]
        self.assertEqual(len(external), 981)
        self.assertEqual(
            self.summary["authoritative_external_patch"]["active_reactions_merged"],
            len(integration_ready),
        )
        active_patch_ids = {
            reaction.id for reaction in self.model.reactions
            if reaction.annotation.get("hx308.union_source_model") == "authoritative_external_chemistry_patch"
        }
        self.assertEqual(active_patch_ids, {row["model_reaction_id"] for row in integration_ready})
        self.assertFalse(any(
            reaction.annotation.get("hx308.union_source_model") == "KEGG_KO_plus_ModelSEED_v1.1.2"
            for reaction in self.model.reactions
        ))

    def test_icy_invalid_species_are_rejected_traceably(self) -> None:
        audit = self.summary["icy_traceable_parser"]
        self.assertEqual(audit["source_reactions"], 1769)
        self.assertEqual(audit["parsed_reactions"], 1766)
        self.assertEqual(len(audit["invalid_species"]), 3)
        self.assertEqual(audit["reactions_referencing_invalid_species"], 3)

    def test_full_annotation_inputs_and_sbml_roundtrip(self) -> None:
        counts = self.summary["annotation_enrichment"]["counts"]
        self.assertEqual(counts["full_proteome_genes_with_ko"], 5473)
        self.assertEqual(counts["full_proteome_genes_with_reaction_candidate"], 1447)
        self.assertEqual(counts["gene_products_sbo_gene"], len(self.model.genes))
        self.assertEqual(self.summary["sbml_roundtrip"]["status"], "PASS")
        self.assertEqual(self.summary["sbml_roundtrip"]["libsbml_error_count"], 0)

    def test_enzyme_catalog_blocks_risk_and_unknown_complex_stoichiometry(self) -> None:
        catalog = rows(REPORT / "enzyme_catalog.tsv")
        self.assertEqual(len(catalog), len(self.model.genes))
        by_gene = {row["gene_id"]: row for row in catalog}
        for row in catalog:
            if row["gene_model_risk"] != "none_identified" or row["complex_stoichiometry_known"] == "no":
                self.assertEqual(row["enzyme_constraint_ready"], "no", row["gene_id"])
        for gene_id in ("A1592", "A1593", "A1117", "A3492"):
            self.assertEqual(by_gene[gene_id]["enzyme_constraint_ready"], "no")
        self.assertIn("likely_truncated_gene_model", by_gene["A1593"]["gene_model_risk"])
        self.assertIn("unknown_complex_stoichiometry", by_gene["A1592"]["constraint_blocker"])

    def test_three_artifacts_have_two_explicit_content_states(self) -> None:
        artifacts = self.summary["model_artifacts"]
        self.assertEqual(set(artifacts), {"high_confidence_curated_subset", "full_reconstruction", "simulation_ready"})
        self.assertEqual(len(self.full_model.reactions), self.full_summary["counts"]["reactions"])
        self.assertEqual(len(self.simulation_model.reactions), len(self.full_model.reactions))
        self.assertEqual(len(self.simulation_model.genes), len(self.full_model.genes))
        for full_reaction in self.full_model.reactions:
            simulation_reaction = self.simulation_model.reactions.get_by_id(full_reaction.id)
            self.assertEqual(full_reaction.bounds, simulation_reaction.bounds)
            self.assertEqual(full_reaction.gene_reaction_rule, simulation_reaction.gene_reaction_rule)
            self.assertEqual(full_reaction.annotation, simulation_reaction.annotation)
        self.assertEqual(self.full_summary["sbml_roundtrip"]["status"], "PASS")
        self.assertEqual(artifacts["simulation_ready"]["sbml_roundtrip"], "PASS")
        self.assertTrue(artifacts["simulation_ready"]["memote_primary"])
        counts = self.full_summary["counts"]
        self.assertEqual(counts["simulation_active_reactions"], 2988)
        self.assertEqual(counts["nonzero_default_bound_reactions"], 2750)
        self.assertEqual(counts["zero_bound_reactions"], 1296)
        self.assertEqual(counts["disabled_repair_reactions"], 1058)
        self.assertEqual(counts["active_flag_zero_bound_reactions"], 238)

    def test_full_draft_retains_all_authoritative_template_genes_and_manual_lipid_rules(self) -> None:
        reconciliation = rows(REPORT / "high_recall_gene_reconciliation.tsv")
        self.assertEqual(len(reconciliation), 1657)
        self.assertTrue(all(row["in_full_evidence_layer"] == "true" for row in reconciliation))
        by_gene = {row["gene_id"]: row for row in reconciliation}
        self.assertEqual(by_gene["A4710"]["in_full_model_gpr"], "false")
        self.assertEqual(by_gene["A4710"]["retained_as_candidate"], "true")
        self.assertEqual(by_gene["A7019"]["in_full_model_gpr"], "false")
        self.assertEqual(by_gene["A7019"]["retained_as_candidate"], "true")
        self.assertIn("EAR_reductase", by_gene["A4710"]["reconciliation_reason"])
        self.assertIn("MCOATA_component", by_gene["A7019"]["reconciliation_reason"])
        lipid = [row for row in rows(ROOT / "config/hx308_stage1_lipid_overrides.tsv") if row["acceptance_state"] == "accepted"]
        for row in lipid:
            self.assertEqual(self.full_model.reactions.get_by_id(row["reaction_id"]).gene_reaction_rule, row["accepted_gpr"])
        incomplete = [
            row for row in rows(REPORT / "full_reconstruction_ledger.tsv")
            if row["source_scope"] == "three_reference_template_GPR" and row["gpr_status"] == "incomplete_GPR"
        ]
        self.assertEqual(len(incomplete), 13)
        self.assertTrue(all(not row["final_gpr"] for row in incomplete))

    def test_full_external_ledger_and_disabled_bounds_are_traceable(self) -> None:
        ledger = rows(REPORT / "full_reconstruction_ledger.tsv")
        external = [row for row in ledger if row["source_scope"].startswith("external_")]
        self.assertEqual(len(external), 1044)
        self.assertEqual(sum(row["source_scope"] == "external_DeepEC_new_reaction_candidate" for row in external), 63)
        self.assertEqual(sum(bool(row["model_reaction_id"]) for row in external), 517)
        for reaction in self.simulation_model.reactions:
            if str(reaction.annotation.get("hx308.simulation_active", "true")).lower() == "false":
                self.assertEqual(reaction.bounds, (0.0, 0.0), reaction.id)
                self.assertEqual(reaction.gene_reaction_rule, "", reaction.id)
        self.assertEqual(self.simulation_model.reactions.get_by_id("HXDRAFT_R00762_c").lower_bound, 0.0)
        self.assertEqual(self.full_model.reactions.get_by_id("HXDRAFT_R00293_c").gene_reaction_rule, "A4434 or A6786")
        self.assertEqual(self.full_model.reactions.get_by_id("HXDRAFT_R00515_m").gene_reaction_rule, "A1181 or A5614 or A7597")
        self.assertEqual(self.full_model.reactions.get_by_id("HXDRAFT_R01836_c").gene_reaction_rule, "")
        self.assertEqual(self.simulation_model.reactions.get_by_id("HXDRAFT_R01836_c").bounds, (0.0, 0.0))
        self.assertEqual(
            set(self.full_model.reactions.get_by_id("HXDRAFT_R01836_c").annotation["hx308.candidate_gene_ids"]),
            {"A0533", "A3226", "A4116", "A4994"},
        )

        for row in ledger:
            if row["final_gpr"]:
                self.assertTrue(row["model_reaction_id"])
                reaction = self.full_model.reactions.get_by_id(row["model_reaction_id"])
                self.assertEqual(row["simulation_active"], "true")
                self.assertEqual(canonical_gpr(row["final_gpr"]), canonical_gpr(reaction.gene_reaction_rule))
            if row["model_reaction_id"] and row["model_reaction_id"] in self.full_model.reactions:
                reaction = self.full_model.reactions.get_by_id(row["model_reaction_id"])
                formal_genes = {gene.id for gene in reaction.genes}
                annotated = reaction.annotation.get("hx308.candidate_gene_ids", [])
                if isinstance(annotated, str):
                    annotated = [item for item in annotated.split(";") if item]
                self.assertTrue(
                    set(filter(None, row["candidate_gene_ids"].split(";"))) <= formal_genes | set(annotated),
                    row["entry_id"],
                )

        coverage = rows(REPORT / "full_model_gpr_coverage.tsv")
        self.assertFalse(any(row["coverage_state"] == "disabled_formal_gpr_error" for row in coverage))
        pks_candidates = [row for row in coverage if row["reaction_id"].startswith(("KSK", "SLI1362"))]
        self.assertTrue(pks_candidates)
        self.assertTrue(all(not row["gpr"] for row in pks_candidates if row["simulation_active"] == "false"))
        pks_ledger = [
            row for row in ledger
            if row["model_reaction_id"].startswith(("KSK", "SLI1362")) and row["simulation_active"] == "false"
        ]
        self.assertTrue(pks_ledger)
        self.assertTrue(all(not row["proposed_gpr"] and not row["final_gpr"] for row in pks_ledger))

        self.assertNotEqual(
            self.full_model.reactions.get_by_id("HXDRAFT_R00293_c").annotation.get("hx308.union_source_model"),
            "iVS1191_scaffold",
        )
        catalog = {row["gene_id"]: row for row in rows(REPORT / "full_draft_enzyme_catalog.tsv")}
        self.assertEqual(catalog["A1181"]["enzyme_constraint_ready"], "no")
        self.assertIn("localization_conflict", catalog["A1181"]["constraint_blocker"])

    def test_configured_comprehensive_tasks_pass_without_energy_leaks(self) -> None:
        task_summary = json.loads(
            (ROOT / "reports/hx308-stage1-qa/comprehensive-simulation-ready/metabolic_tasks_summary.json").read_text(encoding="utf-8")
        )
        self.assertEqual(task_summary["status_counts"], {"PASS": 10, "FAIL": 0, "NOT_CONFIGURED": 7, "ERROR": 0})
        task_rows = {row["task_id"]: row for row in rows(ROOT / "reports/hx308-stage1-qa/comprehensive-simulation-ready/metabolic_tasks.tsv")}
        self.assertEqual(task_rows["NEG_NO_SUBSTRATE_ATP"]["status"], "PASS")

    def test_transport_documentation_matches_machine_summary(self) -> None:
        summary = json.loads(
            (ROOT / "reports/hx308-gpr/transport-complex-completion/summary.json").read_text(encoding="utf-8")
        )
        methods = (ROOT / "docs/research/hx308-transport-complex-gpr-completion.md").read_text(encoding="utf-8")
        report = (ROOT / "reports/hx308-gpr/transport-complex-completion/README.md").read_text(encoding="utf-8")
        already = summary["tcdb_genes_already_in_full_model_gpr"]
        priority = summary["priority_local_TranSyT_candidates"]
        complex_review = summary["transport_triage_counts"]["complex_subunit_or_soluble_ATPase_review"]
        self.assertIn(f"{already}/297 TCDB genes", methods)
        self.assertIn(f"{priority} topology-supported genes", methods)
        self.assertIn(f"{complex_review} additional absent primary-active candidates", methods)
        self.assertIn(f"{already} are already represented", report)
        self.assertIn(f"{priority} topology-supported absent genes", report)
        self.assertIn(f"{complex_review} additional primary-active/soluble-ATPase candidates", report)

    def test_union_readme_reports_memote_for_the_exact_frozen_model(self) -> None:
        from scripts.build_hx308_multireference_union import format_bound_memote_summary

        expected = format_bound_memote_summary(SIMULATION_MODEL_PATH)
        report = (REPORT / "README.md").read_text(encoding="utf-8")
        self.assertIn(expected, report)
        self.assertIn("0.708706", expected)
        self.assertIn("80 passed, 126 failed, 12 skipped", expected)
        self.assertIn("INCOMPLETE", expected)
        self.assertNotIn("pending model-freeze", report.lower())


if __name__ == "__main__":
    unittest.main()
