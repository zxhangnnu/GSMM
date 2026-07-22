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
    import libsbml  # noqa: F401
except ImportError:  # The repository's modeling environment supplies these optional dependencies.
    cobra = None

from gsmm.qa.memote import build_memote_scorecard  # noqa: E402
from gsmm.qa.gate import evaluate_stage1_gate  # noqa: E402
from gsmm.qa.sbml import audit_sbml_fbc_roundtrip  # noqa: E402
from gsmm.qa.sbml import sha256_file  # noqa: E402
from gsmm.qa.tasks import (  # noqa: E402
    close_all_uptake,
    parse_bounds,
    parse_carbon_recovery_rule,
    run_task,
    run_stage1_tasks,
)


def _build_toy_model():
    from cobra import Metabolite, Model, Reaction

    model = Model("stage1_qa_toy")
    glucose_e = Metabolite("glc_e", compartment="e", formula="C6H12O6", charge=0)
    glucose_c = Metabolite("glc_c", compartment="c", formula="C6H12O6", charge=0)
    biomass_c = Metabolite("biomass_c", compartment="c")
    exchange = Reaction("EX_glc_e")
    exchange.bounds = (0, 1000)
    exchange.add_metabolites({glucose_e: -1})
    transport = Reaction("GLCt")
    transport.bounds = (0, 1000)
    transport.add_metabolites({glucose_e: -1, glucose_c: 1})
    synthesis = Reaction("BIOMASS_SYN")
    synthesis.bounds = (0, 1000)
    synthesis.add_metabolites({glucose_c: -1, biomass_c: 1})
    synthesis.gene_reaction_rule = "A1 and A2"
    demand = Reaction("BIOMASS")
    demand.bounds = (0, 1000)
    demand.add_metabolites({biomass_c: -1})
    model.add_reactions([exchange, transport, synthesis, demand])
    model.objective = demand
    return model


def _build_beta_oxidation_toy():
    from cobra import Metabolite, Model, Reaction

    model = Model("beta_oxidation_task_toy")
    palmitate_e = Metabolite("palmitate_e", compartment="e", formula="C16H31O2", charge=-1)
    palmitate_c = Metabolite("palmitate_c", compartment="c", formula="C16H31O2", charge=-1)
    acetyl_coa_e = Metabolite("accoa_e", compartment="e", formula="C23H34N7O17P3S", charge=-4)
    acetyl_coa = Metabolite("accoa_c", compartment="c", formula="C23H34N7O17P3S", charge=-4)
    exchange = Reaction("EX_palmitate_e")
    exchange.bounds = (0, 1000)
    exchange.add_metabolites({palmitate_e: -1})
    acetyl_exchange = Reaction("EX_accoa_e")
    acetyl_exchange.bounds = (0, 1000)
    acetyl_exchange.add_metabolites({acetyl_coa_e: -1})
    acetyl_transport = Reaction("ACCOAt")
    acetyl_transport.bounds = (0, 1000)
    acetyl_transport.add_metabolites({acetyl_coa_e: -1, acetyl_coa: 1})
    transport = Reaction("PALMITATEt")
    transport.bounds = (0, 1000)
    transport.add_metabolites({palmitate_e: -1, palmitate_c: 1})
    full_cycle = Reaction("BETA_FULL")
    full_cycle.bounds = (0, 1000)
    full_cycle.add_metabolites({palmitate_c: -1, acetyl_coa: 8})
    reverse_cycle = Reaction("BETA_REVERSE")
    reverse_cycle.bounds = (-1000, 1000)
    reverse_cycle.add_metabolites({palmitate_c: 1, acetyl_coa: -8})
    shortcut = Reaction("BETA_SHORTCUT")
    shortcut.bounds = (0, 1000)
    shortcut.add_metabolites({palmitate_c: -1, acetyl_coa: 100})
    model.add_reactions([
        exchange, acetyl_exchange, transport, acetyl_transport, full_cycle,
        reverse_cycle, shortcut,
    ])
    return model


def _build_positive_exchange_carbon_toy(coefficient: float = 1.0):
    from cobra import Metabolite, Model, Reaction

    model = Model("positive_exchange_carbon_toy")
    carbon = Metabolite("carbon_c", compartment="c", formula="C", charge=0)
    exchange = Reaction("EX_carbon_c")
    exchange.bounds = (-1000, 0)
    exchange.add_metabolites({carbon: coefficient})
    model.add_reactions([exchange])
    return model


@unittest.skipIf(cobra is None, "COBRApy/libSBML are installed in .venv/modeling")
class Stage1QATests(unittest.TestCase):
    def test_current_qa_readme_matches_frozen_model_and_memote(self) -> None:
        manifest = json.loads((REPO_ROOT / "models/hx308/stage1/manifest.json").read_text(encoding="utf-8"))
        memote = json.loads(
            (REPO_ROOT / "reports/hx308-stage1-qa/final-memote/run_metadata.json").read_text(encoding="utf-8")
        )
        readme = (REPO_ROOT / "reports/hx308-stage1-qa/README.md").read_text(encoding="utf-8")
        model_hash = manifest["artifacts"]["simulation_ready"]["sha256"]
        self.assertEqual(model_hash, memote["model_sha256"])
        self.assertIn(model_hash, readme)
        self.assertIn("4,046 reactions", readme)
        self.assertIn("1,650 个活跃正式 GPR genes", readme)
        self.assertIn("0.708706311627855", readme)
        self.assertLess(readme.index("## 当前结论"), readme.index("## 历史记录"))

    def test_sbml_fbc_roundtrip_and_gpr_gene_existence(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "toy.xml"
            cobra.io.write_sbml_model(_build_toy_model(), str(path))
            result = audit_sbml_fbc_roundtrip(path)
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["counts"]["genes"], 2)
        self.assertFalse(result["missing_gpr_gene_ids"])
        self.assertTrue(result["fbc_enabled"])

    def test_task_runner_distinguishes_pass_from_not_configured(self) -> None:
        definitions = [
            {
                "task_id": "NEG", "area": "negative_control", "test_type": "no_substrate_biomass",
                "condition_id": "no_substrate", "expected": "no_flux", "threshold": "1e-9",
                "required_for_release": "true", "target_semantics": "biomass", "rationale": "test",
            },
            {
                "task_id": "GROW", "area": "growth_medium", "test_type": "growth",
                "condition_id": "toy_medium", "expected": "positive_flux", "threshold": "1e-9",
                "required_for_release": "true", "target_semantics": "biomass", "rationale": "test",
            },
            {
                "task_id": "UNBOUND", "area": "lipid_synthesis", "test_type": "metabolite_production",
                "condition_id": "toy_medium", "expected": "positive_flux", "threshold": "1e-9",
                "required_for_release": "true", "target_semantics": "TAG", "rationale": "test",
            },
            {
                "task_id": "MULTI", "area": "topology", "test_type": "metabolite_production",
                "condition_id": "toy_medium", "expected": "positive_flux", "threshold": "1e-9",
                "required_for_release": "false", "target_semantics": "independent targets", "rationale": "test",
            },
        ]
        bindings = [
            {
                "model_scope": "toy", "task_id": "NEG", "target_type": "reaction",
                "target_ids": "BIOMASS", "condition_bounds": "", "mapping_status": "ready", "notes": "",
            },
            {
                "model_scope": "toy", "task_id": "GROW", "target_type": "reaction",
                "target_ids": "BIOMASS", "condition_bounds": "EX_glc_e=-10,1000", "mapping_status": "ready", "notes": "",
            },
            {
                "model_scope": "toy", "task_id": "UNBOUND", "target_type": "metabolite",
                "target_ids": "", "condition_bounds": "", "mapping_status": "needs_mapping", "notes": "pending",
            },
            {
                "model_scope": "toy", "task_id": "MULTI", "target_type": "metabolite",
                "target_ids": "glc_c;biomass_c", "condition_bounds": "EX_glc_e=-10,1000",
                "mapping_status": "ready", "notes": "",
            },
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "toy.xml"
            definitions_path = root / "definitions.tsv"
            bindings_path = root / "bindings.tsv"
            cobra.io.write_sbml_model(_build_toy_model(), str(model_path))
            for path, rows in ((definitions_path, definitions), (bindings_path, bindings)):
                with path.open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rows)
            results, summary = run_stage1_tasks(
                model_path, definitions_path, bindings_path, model_scope="toy"
            )
        by_id = {row["task_id"]: row for row in results}
        self.assertEqual(by_id["NEG"]["status"], "PASS")
        self.assertEqual(by_id["GROW"]["status"], "PASS")
        self.assertEqual(by_id["UNBOUND"]["status"], "NOT_CONFIGURED")
        self.assertEqual(by_id["MULTI"]["status"], "PASS")
        multi_targets = json.loads(by_id["MULTI"]["target_results_json"])
        self.assertEqual([row["target_id"] for row in multi_targets], ["glc_c", "biomass_c"])
        self.assertTrue(all(row["objective_flux"] == 10.0 for row in multi_targets))
        self.assertEqual(summary["required_task_gate"], "INCOMPLETE")
        self.assertEqual(summary["task_schema_version"], "2.1.0")
        self.assertEqual(summary["target_solve_mode"], "independent_isolated_model_context")

    def test_parse_exchange_bounds_rejects_ambiguous_format(self) -> None:
        self.assertEqual(parse_bounds("EX_a=-10,1000;EX_b=0,5"), {"EX_a": (-10, 1000), "EX_b": (0, 5)})
        with self.assertRaises(ValueError):
            parse_bounds("EX_a=-10")
        for invalid in (
            "EX_a=-10,1000;EX_a=0,1",
            "EX_a=nan,1000",
            "EX_a=10,-10",
        ):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                parse_bounds(invalid)

    def test_carbon_recovery_rule_requires_a_closed_explicit_schema(self) -> None:
        rule = {
            "input_reaction_id": "EX_palmitate_e",
            "input_carbon": 16,
            "product_metabolite_carbons": {"accoa_c": 2},
            "minimum_fraction": 1.0,
            "maximum_fraction": 1.0,
        }
        self.assertEqual(parse_carbon_recovery_rule(json.dumps(rule)), rule)
        invalid = dict(rule)
        invalid["unreviewed_option"] = True
        with self.assertRaises(ValueError):
            parse_carbon_recovery_rule(json.dumps(invalid))
        invalid = dict(rule)
        invalid["minimum_fraction"] = float("nan")
        with self.assertRaises(ValueError):
            parse_carbon_recovery_rule(json.dumps(invalid))
        invalid = dict(rule)
        invalid["input_carbon"] = 16.5
        with self.assertRaises(ValueError):
            parse_carbon_recovery_rule(json.dumps(invalid))
        duplicate_top_level = (
            '{"input_reaction_id":"EX_a","input_reaction_id":"EX_b",'
            '"input_carbon":1,"product_metabolite_carbons":{"a_c":1},'
            '"minimum_fraction":0,"maximum_fraction":1}'
        )
        with self.assertRaises(ValueError):
            parse_carbon_recovery_rule(duplicate_top_level)
        duplicate_product = (
            '{"input_reaction_id":"EX_a","input_carbon":1,'
            '"product_metabolite_carbons":{"a_c":1,"a_c":2},'
            '"minimum_fraction":0,"maximum_fraction":1}'
        )
        with self.assertRaises(ValueError):
            parse_carbon_recovery_rule(duplicate_product)

    def test_carbon_recovery_accepts_positive_unit_exchange_and_rejects_nonunit(self) -> None:
        definition = {
            "task_id": "POSITIVE_EXCHANGE",
            "area": "topology",
            "test_type": "metabolite_production",
            "condition_id": "positive_exchange",
            "expected": "positive_flux",
            "threshold": "1e-9",
            "required_for_release": "true",
        }
        binding = {
            "target_type": "metabolite",
            "target_ids": "carbon_c",
            "condition_bounds": "EX_carbon_c=-1000,1",
            "mapping_status": "ready",
            "required_reaction_ids": "",
            "forbidden_reaction_ids": "",
            "forbidden_uptake_ids": "",
            "net_product_ids": "carbon_c",
            "carbon_recovery_rule": json.dumps({
                "input_reaction_id": "EX_carbon_c",
                "input_carbon": 1,
                "product_metabolite_carbons": {"carbon_c": 1},
                "minimum_fraction": 1.0,
                "maximum_fraction": 1.0,
            }),
            "notes": "",
        }
        result = run_task(
            _build_positive_exchange_carbon_toy(), definition, binding,
            model_scope="toy", model_sha256="test",
        )
        self.assertEqual(result["status"], "PASS")
        target = json.loads(result["target_results_json"])[0]
        self.assertAlmostEqual(target["carbon_recovery_fraction"], 1.0)

        result = run_task(
            _build_positive_exchange_carbon_toy(coefficient=2), definition, binding,
            model_scope="toy", model_sha256="test",
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("unit stoichiometry", result["details"])

    def test_task_runner_enforces_pathway_forbidden_uptake_net_product_and_carbon(self) -> None:
        definition = [{
            "task_id": "PALMITATE_DEGRADATION",
            "area": "fatty_acid_metabolism",
            "test_type": "metabolite_production",
            "condition_id": "defined_beta_oxidation_palmitate_v02",
            "expected": "positive_flux",
            "threshold": "1e-9",
            "required_for_release": "true",
            "target_semantics": "net acetyl-CoA with carbon recovery",
            "rationale": "test",
        }]
        carbon_rule = json.dumps({
            "input_reaction_id": "EX_palmitate_e",
            "input_carbon": 16,
            "product_metabolite_carbons": {"accoa_c": 2},
            "minimum_fraction": 1.0,
            "maximum_fraction": 1.0,
        }, separators=(",", ":"))
        bindings = [{
            "model_scope": "toy",
            "task_id": "PALMITATE_DEGRADATION",
            "target_type": "metabolite",
            "target_ids": "accoa_c",
            "condition_bounds": "EX_palmitate_e=-1,0;EX_accoa_e=-1000,1000",
            "mapping_status": "ready",
            "required_reaction_ids": "PALMITATEt;BETA_FULL",
            "forbidden_reaction_ids": "BETA_SHORTCUT",
            "forbidden_uptake_ids": "EX_accoa_e",
            "net_product_ids": "accoa_c",
            "carbon_recovery_rule": carbon_rule,
            "notes": "",
        }]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "model.xml"
            definitions_path = root / "definitions.tsv"
            bindings_path = root / "bindings.tsv"
            cobra.io.write_sbml_model(_build_beta_oxidation_toy(), str(model_path))
            for path, rows in ((definitions_path, definition), (bindings_path, bindings)):
                with path.open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rows)
            results, summary = run_stage1_tasks(
                model_path, definitions_path, bindings_path, model_scope="toy"
            )
        result = results[0]
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(summary["required_task_gate"], "PASS")
        self.assertEqual(result["condition_bounds"], bindings[0]["condition_bounds"])
        self.assertEqual(result["required_reaction_ids"], "PALMITATEt;BETA_FULL")
        target = json.loads(result["target_results_json"])[0]
        self.assertAlmostEqual(target["objective_flux"], 8.0)
        self.assertAlmostEqual(target["required_reaction_fluxes"]["PALMITATEt"], 1.0)
        self.assertAlmostEqual(target["required_reaction_fluxes"]["BETA_FULL"], 1.0)
        self.assertAlmostEqual(target["forbidden_reaction_fluxes"]["BETA_SHORTCUT"], 0.0)
        self.assertAlmostEqual(target["forbidden_uptake_fluxes"]["EX_accoa_e"], 0.0)
        self.assertAlmostEqual(target["net_product_fluxes"]["accoa_c"], 8.0)
        self.assertAlmostEqual(target["carbon_recovery_fraction"], 1.0)

    def test_task_only_demands_and_constraints_roll_back_and_conflicts_error(self) -> None:
        model = _build_toy_model()
        reaction_ids_before = {reaction.id for reaction in model.reactions}
        bounds_before = {reaction.id: reaction.bounds for reaction in model.reactions}
        objective_before = str(model.objective.expression)
        definition = {
            "task_id": "ROLLBACK",
            "area": "topology",
            "test_type": "metabolite_production",
            "condition_id": "toy_medium",
            "expected": "positive_flux",
            "threshold": "1e-9",
            "required_for_release": "true",
        }
        binding = {
            "target_type": "metabolite",
            "target_ids": "biomass_c",
            "condition_bounds": "EX_glc_e=-10,1000",
            "mapping_status": "ready",
            "required_reaction_ids": "GLCt;BIOMASS_SYN",
            "forbidden_reaction_ids": "",
            "forbidden_uptake_ids": "",
            "net_product_ids": "biomass_c",
            "carbon_recovery_rule": "",
            "notes": "",
        }
        result = run_task(
            model, definition, binding, model_scope="toy", model_sha256="test"
        )
        self.assertEqual(result["status"], "PASS")
        self.assertEqual({reaction.id for reaction in model.reactions}, reaction_ids_before)
        self.assertEqual(
            {reaction.id: reaction.bounds for reaction in model.reactions}, bounds_before
        )
        self.assertEqual(str(model.objective.expression), objective_before)

        contradictory = dict(binding)
        contradictory["forbidden_reaction_ids"] = "BIOMASS_SYN"
        result = run_task(
            model, definition, contradictory, model_scope="toy", model_sha256="test"
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("both required and forbidden", result["details"])

        duplicate_target = dict(binding)
        duplicate_target["target_ids"] = "biomass_c;biomass_c"
        result = run_task(
            model, definition, duplicate_target, model_scope="toy", model_sha256="test"
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("Duplicate identifiers", result["details"])

        invalid_threshold = dict(definition)
        invalid_threshold["threshold"] = "-1"
        result = run_task(
            model, invalid_threshold, binding, model_scope="toy", model_sha256="test"
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("finite and nonnegative", result["details"])

        closed_carbon_input = dict(binding)
        closed_carbon_input["carbon_recovery_rule"] = json.dumps({
            "input_reaction_id": "EX_glc_e",
            "input_carbon": 6,
            "product_metabolite_carbons": {"biomass_c": 1},
            "minimum_fraction": 0.1,
            "maximum_fraction": 1.0,
        })
        closed_carbon_input["condition_bounds"] = ""
        result = run_task(
            model, definition, closed_carbon_input,
            model_scope="toy", model_sha256="test",
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("no uptake capacity", result["details"])

    def test_positive_flux_feasibility_mode_returns_threshold_witness(self) -> None:
        definition = {
            "task_id": "FEASIBILITY_WITNESS",
            "area": "topology",
            "test_type": "metabolite_production",
            "condition_id": "toy_medium",
            "expected": "positive_flux",
            "threshold": "1e-6",
            "required_for_release": "true",
        }
        binding = {
            "target_type": "metabolite",
            "target_ids": "biomass_c",
            "condition_bounds": "EX_glc_e=-10,1000",
            "mapping_status": "ready",
            "required_reaction_ids": "GLCt;BIOMASS_SYN",
            "required_reverse_reaction_ids": "",
            "forbidden_reaction_ids": "",
            "forbidden_uptake_ids": "",
            "net_product_ids": "biomass_c",
            "carbon_recovery_rule": "",
            "notes": "",
        }
        result = run_task(
            _build_toy_model(),
            definition,
            binding,
            model_scope="toy",
            model_sha256="test",
            positive_flux_feasibility=True,
        )
        self.assertEqual(result["status"], "PASS")
        self.assertGreater(float(result["objective_flux"]), 1e-6)
        self.assertIn("positive_flux_threshold_feasibility", result["details"])

    def test_task_runner_requires_reversible_reaction_in_negative_direction(self) -> None:
        definition = {
            "task_id": "REVERSE_BETA",
            "area": "beta_oxidation",
            "test_type": "metabolite_production",
            "condition_id": "palmitate_only",
            "expected": "positive_flux",
            "threshold": "1e-6",
            "required_for_release": "true",
        }
        binding = {
            "target_type": "metabolite",
            "target_ids": "accoa_c",
            "condition_bounds": "EX_palmitate_e=-1,0",
            "mapping_status": "ready",
            "required_reaction_ids": "PALMITATEt",
            "required_reverse_reaction_ids": "BETA_REVERSE",
            "forbidden_reaction_ids": "BETA_FULL;BETA_SHORTCUT",
            "forbidden_uptake_ids": "EX_accoa_e",
            "net_product_ids": "accoa_c",
            "carbon_recovery_rule": json.dumps({
                "input_reaction_id": "EX_palmitate_e",
                "input_carbon": 16,
                "product_metabolite_carbons": {"accoa_c": 2},
                "minimum_fraction": 1.0,
                "maximum_fraction": 1.0,
            }),
            "notes": "",
        }
        result = run_task(
            _build_beta_oxidation_toy(), definition, binding,
            model_scope="toy", model_sha256="test",
        )
        self.assertEqual(result["status"], "PASS")
        target = json.loads(result["target_results_json"])[0]
        self.assertAlmostEqual(
            target["required_reverse_reaction_fluxes"]["BETA_REVERSE"], -1.0
        )

        contradictory = dict(binding)
        contradictory["required_reaction_ids"] = "PALMITATEt;BETA_REVERSE"
        result = run_task(
            _build_beta_oxidation_toy(), definition, contradictory,
            model_scope="toy", model_sha256="test",
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("both flux directions", result["details"])

    def test_no_substrate_task_does_not_treat_infeasible_as_zero_flux(self) -> None:
        from cobra import Metabolite, Model, Reaction

        model = Model("mandatory_maintenance")
        atp = Metabolite("atp_c", compartment="c")
        maintenance = Reaction("ATPM")
        maintenance.bounds = (2, 1000)
        maintenance.add_metabolites({atp: -1})
        model.add_reactions([maintenance])
        definition = [{
            "task_id": "NEG_ATP", "area": "negative_control", "test_type": "no_substrate_energy",
            "condition_id": "no_substrate", "expected": "no_flux", "threshold": "1e-9",
            "required_for_release": "true", "target_semantics": "ATP maintenance", "rationale": "test",
        }]
        bindings = [
            {
                "model_scope": "unrelaxed", "task_id": "NEG_ATP", "target_type": "reaction",
                "target_ids": "ATPM", "condition_bounds": "", "mapping_status": "ready", "notes": "",
            },
            {
                "model_scope": "relaxed", "task_id": "NEG_ATP", "target_type": "reaction",
                "target_ids": "ATPM", "condition_bounds": "ATPM=0,1000", "mapping_status": "ready", "notes": "",
            },
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "model.xml"
            definitions_path = root / "definitions.tsv"
            bindings_path = root / "bindings.tsv"
            cobra.io.write_sbml_model(model, str(model_path))
            for path, rows in ((definitions_path, definition), (bindings_path, bindings)):
                with path.open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rows)
            unrelaxed, _ = run_stage1_tasks(
                model_path, definitions_path, bindings_path, model_scope="unrelaxed"
            )
            relaxed, _ = run_stage1_tasks(
                model_path, definitions_path, bindings_path, model_scope="relaxed"
            )
        self.assertEqual(unrelaxed[0]["status"], "ERROR")
        self.assertEqual(unrelaxed[0]["solver_status"], "infeasible")
        self.assertEqual(unrelaxed[0]["objective_flux"], "nan")
        self.assertEqual(relaxed[0]["status"], "PASS")
        self.assertEqual(relaxed[0]["solver_status"], "optimal")

    def test_close_uptake_handles_both_exchange_sign_conventions(self) -> None:
        from cobra import Metabolite, Model, Reaction

        model = Model("signs")
        negative = Reaction("EX_negative")
        negative.bounds = (-10, 1000)
        negative.add_metabolites({Metabolite("a_e", compartment="e"): -1})
        positive = Reaction("EX_positive")
        positive.bounds = (-1000, 10)
        positive.add_metabolites({Metabolite("b_e", compartment="e"): 1})
        model.add_reactions([negative, positive])
        close_all_uptake(model)
        self.assertEqual(negative.lower_bound, 0)
        self.assertEqual(positive.upper_bound, 0)

    def test_memote_scorecard_retains_total_sections_and_tests(self) -> None:
        payload = {
            "meta": {"packages": {"cobra": "0.31.1"}},
            "tests": {
                "test_metabolites_formula_presence": {
                    "data": [], "duration": 0.1, "format_type": "percent",
                    "message": "", "metric": 0.25, "result": "failed",
                    "summary": "", "title": "Formula presence",
                }
            },
        }
        rows, enriched = build_memote_scorecard(payload)
        self.assertIn("score", enriched)
        self.assertEqual(rows[0]["identifier"], "memote_total_score")
        test = next(row for row in rows if row["identifier"] == "test_metabolites_formula_presence")
        self.assertEqual(test["result"], "failed")
        self.assertEqual(test["score"], "0.75")

    def test_gate_does_not_use_memote_total_as_sole_acceptance(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model = root / "model.xml"
            model.write_text("model", encoding="utf-8")
            model_hash = sha256_file(model)
            sbml = root / "sbml.json"
            metadata = root / "metadata.json"
            tasks = root / "tasks.json"
            scorecard = root / "scorecard.tsv"
            waivers = root / "waivers.tsv"
            html_artifact = root / "memote.html"
            json_artifact = root / "memote.json.gz"
            html_artifact.write_text("html", encoding="utf-8")
            json_artifact.write_text("json", encoding="utf-8")
            sbml.write_text(json.dumps({"model_sha256": model_hash, "status": "PASS"}), encoding="utf-8")
            metadata.write_text(json.dumps({
                "model_sha256": model_hash, "exit_code": 0,
                "versions": {"memote": "0.17.0"}, "memote_total_score": 0.99,
                "artifacts": {
                    "memote.html": sha256_file(html_artifact),
                    "memote.json.gz": sha256_file(json_artifact),
                },
            }), encoding="utf-8")
            tasks.write_text(json.dumps({
                "model_sha256": model_hash, "required_task_gate": "PASS",
                "status_counts": {"PASS": 17},
            }), encoding="utf-8")
            scorecard.write_text(
                "scope\tidentifier\tparameter\tresult\tmetric\tscore\ttitle\n"
                "overall\tmemote_total_score\t\tinformational_not_sole_gate\t0.99\t0.99\tTotal\n"
                "test\ttest_mass_balance\t\tfailed\t0.2\t0.8\tMass balance\n",
                encoding="utf-8",
            )
            waivers.write_text(
                "model_sha256\ttest_id\tparameter\tdecision\trationale\tcurator\treview_date\n",
                encoding="utf-8",
            )
            result = evaluate_stage1_gate(model, sbml, metadata, scorecard, tasks, waivers)
        self.assertEqual(result["overall_gate"], "INCOMPLETE")
        self.assertEqual(result["unresolved_memote_failures"][0]["test_id"], "test_mass_balance")


if __name__ == "__main__":
    unittest.main()
