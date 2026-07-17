from __future__ import annotations

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

try:
    import cobra
except ImportError:
    cobra = None

from gsmm.model_build.stage1 import (  # noqa: E402
    ALIAS_FIELDS,
    DECISION_FIELDS,
    DEPENDENCY_FIELDS,
    MEDIA_FIELDS,
    OVERRIDE_FIELDS,
    BuildInputError,
    build_stage1_model,
)


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def toy_scaffold(path: Path) -> None:
    from cobra import Metabolite, Model, Reaction

    model = Model("iVS_toy")
    a = Metabolite("a_c", compartment="c", formula="C", charge=0)
    b = Metabolite("b_c", compartment="c", formula="C", charge=0)
    c = Metabolite("c_c", compartment="c", formula="C", charge=0)
    d = Metabolite("d_c", compartment="c", formula="C", charge=0)
    r1 = Reaction("R1")
    r1.add_metabolites({a: -1, b: 1})
    r1.gene_reaction_rule = "T66_gene1"
    r2 = Reaction("R2")
    r2.add_metabolites({b: -1, c: 1})
    r2.gene_reaction_rule = "T66_gene2"
    r3 = Reaction("R3")
    r3.add_metabolites({c: -1, d: 1})
    r3.gene_reaction_rule = "T66_gene3"
    biomass = Reaction("biomass")
    biomass.bounds = (0, 1000)
    biomass.add_metabolites({d: -1})
    model.add_reactions([r1, r2, r3, biomass])
    model.objective = biomass
    cobra.io.write_sbml_model(model, str(path))


def accepted_decision(**updates: str) -> dict[str, str]:
    row = {
        "decision_id": "D1", "reaction_id": "R1", "proposed_gpr": "A1",
        "acceptance_state": "accepted", "evidence_grade": "B_supported",
        "decision_source": "synthetic_test", "evidence_refs": "test:evidence",
        "curator": "test_curator", "notes": "",
    }
    row.update(updates)
    return row


@unittest.skipIf(cobra is None, "COBRApy is installed in .venv/modeling")
class Stage1ModelBuildTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.scaffold = self.root / "scaffold.xml"
        toy_scaffold(self.scaffold)
        self.protein = self.root / "proteins.fa"
        self.protein.write_text(">A1\nMA\n>A2\nMA\n>A3\nMA\n>A4\nMA\n>A5946\nMA\n", encoding="utf-8")
        self.decisions = self.root / "accepted.tsv"
        self.overrides = self.root / "overrides.tsv"
        self.dependencies = self.root / "dependencies.tsv"
        self.aliases = self.root / "aliases.tsv"
        self.media = self.root / "media.tsv"
        write_tsv(self.decisions, DECISION_FIELDS, [accepted_decision()])
        write_tsv(self.overrides, OVERRIDE_FIELDS, [])
        write_tsv(self.dependencies, DEPENDENCY_FIELDS, [])
        write_tsv(self.aliases, ALIAS_FIELDS, [])
        write_tsv(self.media, MEDIA_FIELDS, [])

    def tearDown(self) -> None:
        self.temp.cleanup()

    def build(self, name: str = "out") -> Path:
        output = self.root / name
        build_stage1_model(
            scaffold_path=self.scaffold,
            protein_fasta=self.protein,
            decisions_path=self.decisions,
            lipid_overrides_path=self.overrides,
            dependencies_path=self.dependencies,
            aliases_path=self.aliases,
            media_path=self.media,
            output_directory=output,
            model_id="iHX308_test",
            expected_gene_count=5,
        )
        return output

    def test_build_clears_template_genes_and_keeps_dependencies_out_of_gpr(self) -> None:
        write_tsv(self.dependencies, DEPENDENCY_FIELDS, [{
            "dependency_id": "DEP1", "reaction_id": "R1", "gene_id": "A4",
            "dependency_type": "enzyme_activation", "acceptance_state": "accepted",
            "evidence_grade": "A_curated", "evidence_refs": "test:dependency",
            "curator": "test_curator", "notes": "not a GPR leaf",
        }])
        output = self.build()
        model = cobra.io.read_sbml_model(str(output / "iHX308_test.xml"))
        self.assertEqual(model.reactions.R1.gene_reaction_rule, "A1")
        self.assertFalse(model.reactions.R2.gene_reaction_rule)
        self.assertEqual({gene.id for gene in model.genes}, {"A1"})
        self.assertNotIn("A4", {gene.id for gene in model.genes})
        self.assertIn("DEP1", model.reactions.R1.annotation["hx308.enzyme_dependency_id"])
        card = json.loads((output / "model_card.json").read_text())
        self.assertEqual(card["chemistry_and_compartment_scaffold"]["template_gene_count_removed"], 3)
        self.assertEqual(card["chemistry_and_compartment_scaffold"]["structure_before_medium"]["reaction_count"], 4)
        self.assertEqual(card["accepted_enzyme_dependency_count"], 1)
        self.assertEqual(card["medium"]["status"], "all_nutrient_uptake_closed")
        self.assertIn("not_HX308_measured", card["provisional_biomass"]["status"])
        self.assertEqual(json.loads((output / "sbml_roundtrip.json").read_text())["status"], "PASS")
        qa = json.loads((output / "sbml_roundtrip.json").read_text())
        self.assertEqual(
            qa["model_path"],
            (output / "iHX308_test.xml").resolve().as_posix(),
        )
        self.assertNotIn("hx308-stage1-build-", qa["model_path"])

    def test_candidate_is_unresolved_and_never_written(self) -> None:
        write_tsv(self.decisions, DECISION_FIELDS, [
            accepted_decision(),
            accepted_decision(
                decision_id="D2", reaction_id="R2", proposed_gpr="A2",
                acceptance_state="candidate", evidence_grade="C_candidate",
            ),
        ])
        output = self.build()
        model = cobra.io.read_sbml_model(str(output / "iHX308_test.xml"))
        self.assertFalse(model.reactions.R2.gene_reaction_rule)
        with (output / "unresolved_ledger.tsv").open(encoding="utf-8") as handle:
            unresolved = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(unresolved[0]["record_id"], "D2")
        self.assertEqual(unresolved[0]["acceptance_state"], "candidate")

    def test_manual_lipid_override_and_split_alias_are_traceable(self) -> None:
        write_tsv(self.aliases, ALIAS_FIELDS, [{
            "alias_id": "A5946_delta5DES_split_candidate", "parent_gene_id": "A5946",
            "alias_type": "provisional_split", "validation_state": "pending",
            "usage_policy": "metadata_only_until_gene_set_revision",
            "evidence_refs": "test:alias", "notes": "",
        }])
        write_tsv(self.overrides, OVERRIDE_FIELDS, [
            {
                "override_id": "PFA", "reaction_id": "R2",
                "accepted_gpr": "A1 and A2 and A3", "acceptance_state": "accepted",
                "evidence_grade": "A_curated", "override_type": "PUFA_product_complex",
                "traceable_alias_ids": "", "evidence_refs": "test:pfa",
                "curator": "test_curator", "notes": "PPTase remains separate",
            },
            {
                "override_id": "L1", "reaction_id": "R3", "accepted_gpr": "A5946",
                "acceptance_state": "accepted", "evidence_grade": "B_supported",
                "override_type": "split_gene_model_alias",
                "traceable_alias_ids": "A5946_delta5DES_split_candidate",
                "evidence_refs": "test:lipid", "curator": "test_curator", "notes": "",
            },
        ])
        output = self.build()
        model = cobra.io.read_sbml_model(str(output / "iHX308_test.xml"))
        self.assertEqual(model.reactions.R2.gene_reaction_rule, "A1 and A2 and A3")
        self.assertNotIn("A4", model.reactions.R2.gene_reaction_rule)
        self.assertEqual(model.reactions.R3.gene_reaction_rule, "A5946")
        self.assertIn("A5946_delta5DES_split_candidate", model.reactions.R3.annotation["hx308.traceable_alias"])

    def test_rejects_template_gene_missing_gene_and_invalid_gpr(self) -> None:
        cases = [
            ("T66_gene1", "absent from frozen"),
            ("MISSING_A9999", "absent from frozen"),
            ("A1 + A2", "Invalid GPR"),
            ("UNRESOLVED[A1]", "Invalid GPR"),
        ]
        for index, (rule, message) in enumerate(cases):
            with self.subTest(rule=rule):
                write_tsv(self.decisions, DECISION_FIELDS, [accepted_decision(proposed_gpr=rule)])
                output = self.root / f"bad{index}"
                with self.assertRaisesRegex(BuildInputError, message):
                    build_stage1_model(
                        scaffold_path=self.scaffold, protein_fasta=self.protein,
                        decisions_path=self.decisions, lipid_overrides_path=self.overrides,
                        dependencies_path=self.dependencies, aliases_path=self.aliases,
                        media_path=self.media, output_directory=output, model_id="bad",
                        expected_gene_count=5,
                    )
                self.assertFalse(output.exists())

    def test_zero_accepted_refuses_all_model_outputs(self) -> None:
        write_tsv(self.decisions, DECISION_FIELDS, [accepted_decision(
            acceptance_state="candidate", evidence_grade="C_candidate"
        )])
        output = self.root / "zero"
        with self.assertRaisesRegex(BuildInputError, "Zero accepted"):
            build_stage1_model(
                scaffold_path=self.scaffold, protein_fasta=self.protein,
                decisions_path=self.decisions, lipid_overrides_path=self.overrides,
                dependencies_path=self.dependencies, aliases_path=self.aliases,
                media_path=self.media, output_directory=output, model_id="zero",
                expected_gene_count=5,
            )
        self.assertFalse(output.exists())

    def test_accepted_low_grade_and_unmapped_medium_are_refused(self) -> None:
        write_tsv(self.decisions, DECISION_FIELDS, [accepted_decision(evidence_grade="C_candidate")])
        with self.assertRaisesRegex(BuildInputError, "disallowed evidence grade"):
            self.build("bad_grade")
        write_tsv(self.decisions, DECISION_FIELDS, [accepted_decision()])
        write_tsv(self.media, MEDIA_FIELDS, [{
            "medium_id": "HX308_YPD_GLC20", "exchange_reaction_id": "",
            "lower_bound": "", "upper_bound": "",
            "mapping_status": "pending_component_to_exchange_mapping",
            "component_class": "complex_rich_medium", "source": "test", "notes": "not ready",
        }])
        with self.assertRaisesRegex(BuildInputError, "not fully mapped"):
            build_stage1_model(
                scaffold_path=self.scaffold, protein_fasta=self.protein,
                decisions_path=self.decisions, lipid_overrides_path=self.overrides,
                dependencies_path=self.dependencies, aliases_path=self.aliases,
                media_path=self.media, output_directory=self.root / "bad_medium",
                model_id="bad_medium", selected_medium="HX308_YPD_GLC20",
                expected_gene_count=5,
            )


if __name__ == "__main__":
    unittest.main()
