from __future__ import annotations

import csv
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch as mock_patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

try:
    import cobra
except ImportError:
    cobra = None

from gsmm.model_build.external_chemistry_patch import (  # noqa: E402
    canonical_stoichiometry,
    parse_rhea_equation,
    write_patch_bundle,
)


class ExternalChemistryUnitTests(unittest.TestCase):
    def test_canonical_stoichiometry_ignores_scale_and_orientation(self) -> None:
        first = canonical_stoichiometry([(-1, "a"), (2, "b")])
        second = canonical_stoichiometry([(2, "a"), (-4, "b")])
        self.assertEqual(first, second)

    def test_rhea_crosswalk_requires_unique_compound_aliases(self) -> None:
        stoich, chebi, state = parse_rhea_equation(
            "2 CHEBI:1 + CHEBI:2 = CHEBI:3",
            {"1": {"a"}, "2": {"b"}, "3": {"c"}},
        )
        self.assertEqual(state, "unique_chebi_to_modelseed_crosswalk")
        self.assertEqual(chebi, ["1", "2", "3"])
        self.assertEqual(stoich, [(-2.0, "a"), (-1.0, "b"), (1.0, "c")])
        self.assertIn(
            "ambiguous",
            parse_rhea_equation(
                "CHEBI:1 = CHEBI:3",
                {"1": {"a", "a2"}, "3": {"c"}},
            )[2],
        )


@unittest.skipIf(cobra is None, "COBRApy is installed in .venv/modeling")
class ExternalChemistryPublicationTests(unittest.TestCase):
    def _model(self) -> object:
        from cobra import Metabolite, Model, Reaction

        model = Model("patch_test")
        a = Metabolite("a_c", formula="C", charge=0, compartment="c")
        b = Metabolite("b_c", formula="C", charge=0, compartment="c")
        reaction = Reaction("R")
        reaction.add_metabolites({a: -1, b: 1})
        reaction.gene_reaction_rule = "A1"
        model.add_reactions([reaction])
        return model

    def test_failed_staging_is_never_published(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            evidence = root / "evidence.txt"
            evidence.write_text("evidence\n", encoding="utf-8")
            output = root / "published"
            with mock_patch(
                "gsmm.model_build.external_chemistry_patch.audit_sbml_fbc_roundtrip",
                return_value={"status": "FAIL"},
            ):
                with self.assertRaisesRegex(ValueError, "failed SBML QA"):
                    write_patch_bundle(
                        output_directory=output,
                        patch=self._model(),
                        adjudication=[],
                        reaction_patch=[],
                        metabolite_patch=[],
                        gpr_patch=[],
                        rhea_crosswalk=[],
                        summary={},
                        input_paths={"evidence": evidence},
                    )
            self.assertFalse(output.exists())
            self.assertFalse(list(root.glob(".published.staging-*")))

    def test_published_project_bundle_manifest_and_scientific_guards(self) -> None:
        output = ROOT / "data/processed/hx308/model/external_chemistry_patch"
        summary = __import__("json").loads(
            (output / "summary.json").read_text(encoding="utf-8")
        )
        self.assertEqual(summary["accepted_patch_reactions"], 5)
        self.assertEqual(summary["integration_ready_reactions"], 3)
        self.assertEqual(summary["patch_only_direction_pending_reactions"], 2)
        self.assertTrue(
            summary["safety"]["all_patch_reactions_mass_charge_balanced"]
        )
        self.assertFalse(summary["safety"]["gapfill_used"])
        with (output / "manifest.tsv").open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                artifact = output / row["artifact"]
                self.assertEqual(artifact.stat().st_size, int(row["bytes"]))
                self.assertEqual(
                    hashlib.sha256(artifact.read_bytes()).hexdigest(),
                    row["sha256"],
                )
        model = cobra.io.read_sbml_model(
            str(output / "hx308_external_chemistry_patch.xml")
        )
        self.assertEqual(len(model.reactions), 5)
        self.assertTrue(all(not rxn.check_mass_balance() for rxn in model.reactions))
        with (output / "gpr_decisions.tsv").open(encoding="utf-8") as handle:
            decisions = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(sum(row["ec_ready"] == "false" for row in decisions), 2)


if __name__ == "__main__":
    unittest.main()
