from __future__ import annotations

import csv
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
FERMENTATION_MEDIUM = "HX308_fermentation_v1"
SEED_MEDIUM = "HX308_seed_v2"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class FermentationMediumRecipeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.recipe_rows = read_tsv(REPO_ROOT / "config/hx308_media_recipes.tsv")
        cls.component_rows = read_tsv(REPO_ROOT / "config/hx308_media_components.tsv")
        cls.composition_rows = read_tsv(REPO_ROOT / "config/hx308_media_final_composition.tsv")
        cls.by_medium = {
            medium_id: {
                row["formula_or_product"]: row
                for row in cls.composition_rows
                if row["medium_id"] == medium_id
            }
            for medium_id in (FERMENTATION_MEDIUM, SEED_MEDIUM)
        }

    def test_recipe_is_registered_for_v03_without_v02_exchange_binding(self) -> None:
        matches = [row for row in self.recipe_rows if row["medium_id"] == FERMENTATION_MEDIUM]
        self.assertEqual(len(matches), 1)
        self.assertEqual(matches[0]["glucose_g_l"], "100")
        self.assertEqual(
            matches[0]["model_use_status"],
            "registered_for_v03_intake_pending_exchange_binding",
        )

    def test_user_specified_main_composition_is_exact_and_nacl_is_absent(self) -> None:
        fermentation = self.by_medium[FERMENTATION_MEDIUM]
        fermentation_rows = [
            row for row in self.composition_rows if row["medium_id"] == FERMENTATION_MEDIUM
        ]
        expected_g_l = {
            "Na2SO4": "12",
            "MgSO4·7H2O": "2",
            "(NH4)2SO4": "4",
            "KCl": "0.5",
            "K2SO4": "0.7",
            "CaCl2": "0.15",
            "monosodium glutamate": "20",
            "glucose": "100",
            "KH2PO4": "4",
            "yeast extract": "4",
        }
        self.assertEqual(len(fermentation_rows), 21)
        self.assertNotIn("NaCl", fermentation)
        self.assertNotIn(
            "NaCl",
            {
                row["formula_as_written"]
                for row in self.component_rows
                if row["medium_id"] == FERMENTATION_MEDIUM
            },
        )
        for component, concentration in expected_g_l.items():
            self.assertEqual(fermentation[component]["final_concentration_g_l"], concentration)
            self.assertEqual(fermentation[component]["confirmation_status"], "confirmed_by_user")

    def test_unmentioned_vitamins_and_trace_additions_match_seed_medium(self) -> None:
        fermentation = self.by_medium[FERMENTATION_MEDIUM]
        seed = self.by_medium[SEED_MEDIUM]
        inherited = {
            "vitamin B1 stock",
            "vitamin B6 stock",
            "vitamin B12 stock",
            "MnCl2 (hydrate unspecified)",
            "ZnSO4 (hydrate unspecified)",
            "CoCl2 (hydrate unspecified)",
            "Na2MoO4? (exact formula unclear)",
            "CuSO4 (hydrate unspecified)",
            "NiSO4 (hydrate unspecified)",
            "FeSO4 (hydrate unspecified)",
            "concentrated H2SO4",
        }
        for component in inherited:
            self.assertIn(component, fermentation)
            self.assertEqual(
                fermentation[component]["final_concentration_value"],
                seed[component]["final_concentration_value"],
            )
            self.assertEqual(
                fermentation[component]["final_concentration_unit"],
                seed[component]["final_concentration_unit"],
            )


if __name__ == "__main__":
    unittest.main()
