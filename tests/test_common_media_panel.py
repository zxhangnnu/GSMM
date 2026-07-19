from __future__ import annotations

import csv
import hashlib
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

from gsmm.qa.common_media_panel import (  # noqa: E402
    _variant_bounds,
    expand_medium,
    load_config,
    run_panel,
)


def _toy_model():
    from cobra import Metabolite, Model, Reaction

    model = Model("common_media_toy")
    metabolites = {
        "glc_e": Metabolite("glc_e", compartment="e", formula="C6H12O6", charge=0),
        "glc_c": Metabolite("glc_c", compartment="c", formula="C6H12O6", charge=0),
        "nh3_e": Metabolite("nh3_e", compartment="e", formula="H4N", charge=1),
        "nh3_c": Metabolite("nh3_c", compartment="c", formula="H4N", charge=1),
        "o2_e": Metabolite("o2_e", compartment="e", formula="O2", charge=0),
        "o2_c": Metabolite("o2_c", compartment="c", formula="O2", charge=0),
    }
    reactions = []
    for exchange_id, metabolite_id in (
        ("EX_glc_e", "glc_e"), ("EX_nh3_e", "nh3_e"), ("EX_o2_e", "o2_e"),
    ):
        reaction = Reaction(exchange_id)
        reaction.bounds = (0, 1000)
        reaction.add_metabolites({metabolites[metabolite_id]: -1})
        reactions.append(reaction)
    for reaction_id, external, internal in (
        ("GLCt", "glc_e", "glc_c"),
        ("NH3t", "nh3_e", "nh3_c"),
        ("O2t", "o2_e", "o2_c"),
    ):
        reaction = Reaction(reaction_id)
        reaction.bounds = (0, 1000)
        reaction.add_metabolites({metabolites[external]: -1, metabolites[internal]: 1})
        reactions.append(reaction)
    biomass = Reaction("biomass")
    biomass.bounds = (0, 1000)
    biomass.add_metabolites({
        metabolites["glc_c"]: -1,
        metabolites["nh3_c"]: -1,
        metabolites["o2_c"]: -1,
    })
    reactions.append(biomass)
    inherited_sink = Reaction("SK_glc_c")
    inherited_sink.bounds = (-1000, 1000)
    inherited_sink.add_metabolites({metabolites["glc_c"]: -1})
    reactions.append(inherited_sink)
    model.add_reactions(reactions)
    model.objective = biomass
    return model


def _config(model_hash: str) -> dict[str, object]:
    component_sets = {
        "base": {
            "EX_o2_e": {
                "lower_bound": -20,
                "component_class": "physical_support",
                "note": "oxygen",
            },
            "EX_nh3_e": {
                "lower_bound": -2,
                "component_class": "defined_nitrogen",
                "note": "ammonia",
            },
        }
    }
    media = [
        {
            "medium_id": "reference",
            "medium_name": "Reference glucose",
            "group": "defined",
            "organism_scope": "toy",
            "medium_type": "defined",
            "mapping_precision": "exact",
            "source_ids": ["TOY"],
            "recipe_summary": "glucose and ammonia",
            "component_sets": ["base"],
            "bounds": {
                "EX_glc_e": {
                    "lower_bound": -10,
                    "component_class": "defined_carbon",
                    "note": "glucose",
                }
            },
        },
        {
            "medium_id": "light_only",
            "medium_name": "Light-only placeholder",
            "group": "phototrophic",
            "organism_scope": "toy phototroph",
            "medium_type": "defined_phototrophic",
            "mapping_precision": "light_unmapped",
            "source_ids": ["TOY"],
            "recipe_summary": "no organic carbon",
            "component_sets": ["base"],
            "bounds": {},
            "light_requirement": "required",
        },
    ]
    return {
        "schema_version": "1.0.0",
        "model_id": "toy",
        "model_path": "toy.xml",
        "expected_model_sha256": model_hash,
        "biomass_reaction_id": "biomass",
        "reference_medium_id": "reference",
        "growth_threshold": 1e-7,
        "source_registry_path": "sources.tsv",
        "expected_source_registry_sha256": hashlib.sha256(
            b"source_id\ttitle\nTOY\tToy source\n"
        ).hexdigest(),
        "component_sets": component_sets,
        "media": media,
        "rescue_components": [
            {"rescue_id": "add_glucose", "exchange_id": "EX_glc_e", "lower_bound": -10}
        ],
        "experimental_panel": [
            {
                "priority": 1,
                "medium_id": "reference",
                "role": "positive",
                "selection_reason": "toy control",
            }
        ],
    }


@unittest.skipIf(cobra is None, "COBRApy is installed in .venv/modeling")
class CommonMediaPanelTests(unittest.TestCase):
    def test_formula_driven_variants_close_all_carbon_or_nitrogen(self) -> None:
        model = _toy_model()
        config = _config("0" * 64)
        expanded = expand_medium(config, config["media"][0])
        carbon_bounds, carbon_removed = _variant_bounds(model, expanded, "carbon_free")
        nitrogen_bounds, nitrogen_removed = _variant_bounds(model, expanded, "nitrogen_free")
        self.assertEqual(carbon_bounds["EX_glc_e"][0], 0)
        self.assertEqual(carbon_bounds["EX_nh3_e"][0], -2)
        self.assertEqual(carbon_removed, ["EX_glc_e"])
        self.assertEqual(nitrogen_bounds["EX_nh3_e"][0], 0)
        self.assertEqual(nitrogen_bounds["EX_glc_e"][0], -10)
        self.assertEqual(nitrogen_removed, ["EX_nh3_e"])

    def test_full_run_is_hash_bound_and_emits_controls(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "toy.xml"
            cobra.io.write_sbml_model(_toy_model(), str(model_path))
            model_hash = hashlib.sha256(model_path.read_bytes()).hexdigest()
            config_path = root / "config.json"
            config_path.write_text(json.dumps(_config(model_hash)), encoding="utf-8")
            (root / "sources.tsv").write_text(
                "source_id\ttitle\nTOY\tToy source\n", encoding="utf-8",
            )
            output = root / "report"
            summary = run_panel(config_path, output, root)
            self.assertEqual(summary["medium_count"], 2)
            self.assertEqual(summary["prediction_count"], 8)
            with (output / "media_predictions.tsv").open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            indexed = {(row["medium_id"], row["variant"]): row for row in rows}
            self.assertEqual(indexed[("reference", "aerobic")]["predicted_growth"], "true")
            self.assertEqual(indexed[("reference", "anoxic")]["predicted_growth"], "false")
            self.assertEqual(indexed[("reference", "carbon_free")]["predicted_growth"], "false")
            self.assertEqual(indexed[("reference", "nitrogen_free")]["predicted_growth"], "false")
            self.assertEqual(indexed[("light_only", "aerobic")]["scope_status"], "LIGHT_INPUT_UNMAPPED")
            manifest = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
            for filename, digest in manifest["artifacts"].items():
                self.assertEqual(hashlib.sha256((output / filename).read_bytes()).hexdigest(), digest)

    def test_model_hash_mismatch_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cobra.io.write_sbml_model(_toy_model(), str(root / "toy.xml"))
            config_path = root / "config.json"
            config_path.write_text(json.dumps(_config("0" * 64)), encoding="utf-8")
            (root / "sources.tsv").write_text(
                "source_id\ttitle\nTOY\tToy source\n", encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Model SHA-256 mismatch"):
                run_panel(config_path, root / "report", root)

    def test_source_registry_hash_mismatch_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "toy.xml"
            cobra.io.write_sbml_model(_toy_model(), str(model_path))
            model_hash = hashlib.sha256(model_path.read_bytes()).hexdigest()
            config_path = root / "config.json"
            config_path.write_text(json.dumps(_config(model_hash)), encoding="utf-8")
            (root / "sources.tsv").write_text(
                "source_id\ttitle\nTOY\tChanged source\n", encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Source registry SHA-256 mismatch"):
                run_panel(config_path, root / "report", root)

    def test_config_requires_known_component_sets_and_sources(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "config.json"
            config = _config("0" * 64)
            config["media"][0]["component_sets"] = ["missing"]
            path.write_text(json.dumps(config), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "unknown component sets"):
                load_config(path)


if __name__ == "__main__":
    unittest.main()
