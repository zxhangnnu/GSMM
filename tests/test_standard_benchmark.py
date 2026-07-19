from __future__ import annotations

import csv
import copy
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

from gsmm.qa.standard_benchmark import (  # noqa: E402
    _format,
    _safe_growth,
    biomass_precursor_analysis,
    build_checklist,
    flux_solution_space,
    growth_conditions,
    mass_charge_audit,
    model_inventory,
    product_analysis,
    run_benchmark,
    source_screen,
    write_comparison,
)


def _toy_model():
    from cobra import Metabolite, Model, Reaction

    model = Model("standard_benchmark_toy")
    glc_e = Metabolite("glc_e", compartment="e", formula="C6H12O6", charge=0)
    glc_c = Metabolite("glc_c", compartment="c", formula="C6H12O6", charge=0)
    product_c = Metabolite("product_c", compartment="c", formula="C6H12O6", charge=0)
    product_e = Metabolite("product_e", compartment="e", formula="C6H12O6", charge=0)
    exchange = Reaction("EX_glc_e")
    exchange.bounds = (0, 1000)
    exchange.add_metabolites({glc_e: -1})
    transport = Reaction("GLCt")
    transport.bounds = (0, 1000)
    transport.add_metabolites({glc_e: -1, glc_c: 1})
    transport.gene_reaction_rule = "G1"
    biomass = Reaction("biomass")
    biomass.bounds = (0, 1000)
    biomass.add_metabolites({glc_c: -1})
    biomass.gene_reaction_rule = "G2"
    synthesis = Reaction("PRODUCT_SYN")
    synthesis.bounds = (0, 1000)
    synthesis.add_metabolites({glc_c: -1, product_c: 1})
    synthesis.gene_reaction_rule = "G3"
    secretion = Reaction("PRODUCTt")
    secretion.bounds = (0, 1000)
    secretion.add_metabolites({product_c: -1, product_e: 1})
    product_exchange = Reaction("EX_product_e")
    product_exchange.bounds = (0, 1000)
    product_exchange.add_metabolites({product_e: -1})
    model.add_reactions([exchange, transport, biomass, synthesis, secretion, product_exchange])
    model.objective = biomass
    return model


@unittest.skipIf(cobra is None, "COBRApy is installed in .venv/modeling")
class StandardBenchmarkTests(unittest.TestCase):
    def test_full_toy_run_is_hash_bound_and_comparable(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "model").mkdir()
            model_path = root / "model/toy.xml"
            cobra.io.write_sbml_model(_toy_model(), str(model_path))
            model_hash = hashlib.sha256(model_path.read_bytes()).hexdigest()
            bindings = root / "bindings.tsv"
            with bindings.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=(
                        "model_scope", "task_id", "target_type", "target_ids",
                        "condition_bounds", "mapping_status",
                    ),
                    delimiter="\t",
                )
                writer.writeheader()
                writer.writerow({
                    "model_scope": "toy",
                    "task_id": "GROWTH_TOY",
                    "target_type": "reaction",
                    "target_ids": "biomass",
                    "condition_bounds": "EX_glc_e=-10,1000",
                    "mapping_status": "ready",
                })
            evidence = []
            for evidence_id in ("sbml_roundtrip", "memote", "metabolic_tasks", "energy_cycle"):
                evidence_path = root / f"{evidence_id}.json"
                evidence_path.write_text(
                    json.dumps({"model_sha256": model_hash, "status": "PASS"}),
                    encoding="utf-8",
                )
                evidence.append({
                    "evidence_id": evidence_id,
                    "path": evidence_path.name,
                    "model_hash_field": "model_sha256",
                    "status_field": "status",
                    "accepted_reported_statuses": ["PASS"],
                })
            config = {
                "schema_version": "1.0.0",
                "model_id": "toy",
                "model_path": "model/toy.xml",
                "expected_model_sha256": model_hash,
                "biomass_reaction_id": "biomass",
                "pseudo_reaction_ids": ["biomass"],
                "task_bindings_path": "bindings.tsv",
                "conditions": [{"condition_id": "minimal", "task_id": "GROWTH_TOY"}],
                "baseline_condition_id": "minimal",
                "essentiality_condition_ids": ["minimal"],
                "reported_essentiality_condition_id": "minimal",
                "robustness_axes": [],
                "source_screens": [],
                "products": [{
                    "product_id": "DHA",
                    "target_type": "exchange",
                    "target_id": "EX_product_e",
                    "forbidden_uptake_ids": ["EX_product_e"],
                    "carbon_atoms": 6,
                    "carbon_source_exchange_id": "EX_glc_e",
                    "carbon_source_atoms": 6,
                    "run_gene_dependency": True,
                }],
                "external_evidence": evidence,
                "experimental_validation": {"available": False},
                "fva_fractions": [1.0],
                "production_growth_fractions": [0.0, 0.5, 1.0],
            }
            config_path = root / "config.json"
            config_path.write_text(json.dumps(config), encoding="utf-8")
            output = root / "report"
            summary = run_benchmark(config_path, output, root)

            self.assertEqual(summary["run_status"], "COMPLETED_WITH_DECLARED_LIMITATIONS")
            self.assertEqual(summary["model_sha256"], model_hash)
            self.assertEqual(summary["essentiality"]["strict_essential_gene_count"], 2)
            self.assertAlmostEqual(summary["products"][0]["maximum_product_flux"], 10.0)
            self.assertEqual(summary["experimental_validation"]["status"], "NOT_AVAILABLE")
            manifest = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
            for filename, digest in manifest["artifacts"].items():
                observed = hashlib.sha256((output / filename).read_bytes()).hexdigest()
                self.assertEqual(observed, digest)

            first_manifest = (output / "run_manifest.json").read_bytes()
            run_benchmark(config_path, output, root)
            self.assertEqual(
                first_manifest,
                (output / "run_manifest.json").read_bytes(),
            )

            comparison = root / "comparison.tsv"
            write_comparison([summary], comparison)
            rows = list(csv.DictReader(comparison.open(encoding="utf-8"), delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["model_id"], "toy")
            self.assertEqual(rows[0]["strict_essential_genes"], "2")

            bad_artifact = copy.deepcopy(config)
            bad_artifact["external_evidence"][0]["expected_artifact_sha256"] = "0" * 64
            bad_artifact_path = root / "bad-artifact.json"
            bad_artifact_path.write_text(json.dumps(bad_artifact), encoding="utf-8")
            with self.assertRaisesRegex(
                ValueError, "External evidence preflight failed: sbml_roundtrip"
            ):
                run_benchmark(bad_artifact_path, root / "bad-artifact-run", root)

            missing_binding = copy.deepcopy(config)
            missing_binding["external_evidence"][0].pop("model_hash_field")
            missing_binding_path = root / "missing-binding.json"
            missing_binding_path.write_text(json.dumps(missing_binding), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "must bind model_hash_field"):
                run_benchmark(missing_binding_path, root / "missing-binding-run", root)

            missing_status_allowlist = copy.deepcopy(config)
            missing_status_allowlist["external_evidence"][0].pop(
                "accepted_reported_statuses"
            )
            missing_status_path = root / "missing-status.json"
            missing_status_path.write_text(
                json.dumps(missing_status_allowlist), encoding="utf-8"
            )
            with self.assertRaisesRegex(ValueError, "accepted_reported_statuses"):
                run_benchmark(missing_status_path, root / "missing-status-run", root)

            string_allowlist = copy.deepcopy(config)
            string_allowlist["external_evidence"][0][
                "accepted_reported_statuses"
            ] = "PASS"
            string_allowlist_path = root / "string-allowlist.json"
            string_allowlist_path.write_text(
                json.dumps(string_allowlist), encoding="utf-8"
            )
            with self.assertRaisesRegex(ValueError, "non-empty JSON array"):
                run_benchmark(
                    string_allowlist_path, root / "string-allowlist-run", root
                )

            null_allowlist = copy.deepcopy(config)
            null_allowlist["external_evidence"][0][
                "accepted_reported_statuses"
            ] = [None]
            null_allowlist_path = root / "null-allowlist.json"
            null_allowlist_path.write_text(json.dumps(null_allowlist), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "unsupported value"):
                run_benchmark(null_allowlist_path, root / "null-allowlist-run", root)

            (root / "sbml_roundtrip.json").write_text(
                json.dumps({"model_sha256": model_hash}), encoding="utf-8"
            )
            with self.assertRaisesRegex(
                ValueError, "External evidence preflight failed: sbml_roundtrip"
            ):
                run_benchmark(config_path, root / "missing-status-field-run", root)

            strict_type_config = copy.deepcopy(config)
            strict_type_config["external_evidence"][0][
                "accepted_reported_statuses"
            ] = [0]
            strict_type_path = root / "strict-status-type.json"
            strict_type_path.write_text(
                json.dumps(strict_type_config), encoding="utf-8"
            )
            (root / "sbml_roundtrip.json").write_text(
                json.dumps({"model_sha256": model_hash, "status": False}),
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                ValueError, "External evidence preflight failed: sbml_roundtrip"
            ):
                run_benchmark(strict_type_path, root / "strict-status-type-run", root)

            (root / "sbml_roundtrip.json").write_text(
                json.dumps({"status": "PASS"}), encoding="utf-8"
            )
            with self.assertRaisesRegex(
                ValueError, "External evidence preflight failed: sbml_roundtrip"
            ):
                run_benchmark(config_path, root / "missing-evidence-hash-run", root)
            (root / "sbml_roundtrip.json").write_text(
                json.dumps({"model_sha256": model_hash, "status": "PASS"}),
                encoding="utf-8",
            )

            (root / "memote.json").write_text(
                json.dumps({"model_sha256": model_hash, "status": "FAIL"}),
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "External evidence preflight failed: memote"):
                run_benchmark(config_path, root / "must-not-run", root)

    def test_sub_tolerance_flux_is_never_reported_as_positive(self) -> None:
        model = _toy_model()
        trace_flux = 4e-8
        condition = {
            "condition_id": "trace",
            "task_id": "TRACE",
            "condition_bounds": f"EX_glc_e={-trace_flux},1000",
            "interpretation": "solver-tolerance regression",
        }

        with model:
            model.reactions.EX_glc_e.lower_bound = -trace_flux
            model.objective = model.reactions.biomass
            growth, status = _safe_growth(model)
        self.assertEqual(status, "optimal")
        self.assertEqual(growth, 0.0)
        self.assertEqual(_format(trace_flux), "0.0")

        growth_rows = growth_conditions(model, {"trace": condition}, "biomass")
        self.assertEqual(growth_rows[0]["growth_flux"], 0.0)
        self.assertFalse(growth_rows[0]["growth_positive"])

        source_rows = source_screen(
            model,
            condition,
            "biomass",
            [{
                "screen_id": "trace_source",
                "replace_exchange_reaction_id": "EX_glc_e",
                "sources": [{
                    "source_id": "trace_glucose",
                    "exchange_reaction_id": "EX_glc_e",
                    "uptake_limit": trace_flux,
                }],
            }],
        )
        self.assertEqual(_format(source_rows[0]["growth_flux"]), "0.0")
        self.assertEqual(_format(source_rows[0]["source_uptake_flux"]), "0.0")
        self.assertFalse(source_rows[0]["growth_positive"])
        self.assertFalse(source_rows[0]["source_used"])
        self.assertFalse(source_rows[0]["supports_growth"])

        precursor_rows = biomass_precursor_analysis(model, condition, "biomass")
        self.assertEqual(_format(precursor_rows[0]["maximum_demand_flux"]), "0.0")
        self.assertFalse(precursor_rows[0]["producible"])

        product_rows, _, _ = product_analysis(
            model,
            condition,
            "biomass",
            [{
                "product_id": "TRACE_PRODUCT",
                "target_type": "exchange",
                "target_id": "EX_product_e",
                "forbidden_uptake_ids": ["EX_product_e"],
                "run_gene_dependency": False,
            }],
            [0.0],
        )
        self.assertEqual(_format(product_rows[0]["maximum_product_flux"]), "0.0")

        flux_summary, flux_rows, _, fva_rows, _ = flux_solution_space(
            model, condition, "biomass", [1.0]
        )
        self.assertEqual(_format(flux_summary["fba_objective"]), "0.0")
        self.assertTrue(all(not row["active_fba"] for row in flux_rows))
        self.assertTrue(all(not row["active_pfba"] for row in flux_rows))
        self.assertTrue(all(row["can_be_zero"] for row in fva_rows))

        inventory, _ = model_inventory(model)
        mass_summary, _ = mass_charge_audit(model, {"biomass"})
        evidence_rows = [
            {
                "evidence_id": evidence_id,
                "exists": True,
                "identity_bound": True,
                "model_identity_matches": True,
                "artifact_hash_matches": True,
                "status_accepted": True,
            }
            for evidence_id in (
                "energy_cycle", "sbml_roundtrip", "memote", "metabolic_tasks"
            )
        ]
        checklist = build_checklist(
            inventory=inventory,
            mass_charge=mass_summary,
            flux_summary=flux_summary,
            growth_rows=growth_rows,
            precursor_rows=precursor_rows,
            gene_rows=[],
            reaction_rows=[],
            product_rows=product_rows,
            synthetic_rows=[],
            evidence_rows=evidence_rows,
            experimental_validation_available=False,
        )
        statuses = {row["check_id"]: row["status"] for row in checklist}
        self.assertEqual(statuses["NP41"], "FAIL")
        self.assertEqual(statuses["NP60"], "FAIL")
        self.assertEqual(statuses["NP68"], "FAIL")

    def test_model_hash_mismatch_is_rejected_before_analysis(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "toy.xml"
            cobra.io.write_sbml_model(_toy_model(), str(model_path))
            config = {
                "schema_version": "1.0.0",
                "model_id": "toy",
                "model_path": "toy.xml",
                "expected_model_sha256": "0" * 64,
                "biomass_reaction_id": "biomass",
                "task_bindings_path": "missing.tsv",
                "conditions": [],
                "baseline_condition_id": "missing",
                "essentiality_condition_ids": [],
                "robustness_axes": [],
                "source_screens": [],
                "products": [],
                "external_evidence": [],
            }
            config_path = root / "config.json"
            config_path.write_text(json.dumps(config), encoding="utf-8")
            missing_expected = copy.deepcopy(config)
            missing_expected.pop("expected_model_sha256")
            missing_expected_path = root / "missing-expected.json"
            missing_expected_path.write_text(
                json.dumps(missing_expected), encoding="utf-8"
            )
            with self.assertRaisesRegex(ValueError, "missing fields"):
                run_benchmark(missing_expected_path, root / "missing-expected", root)
            with self.assertRaisesRegex(ValueError, "Model hash mismatch"):
                run_benchmark(config_path, root / "report", root)
