from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

from cobra.io import load_json_model, load_matlab_model


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_baseline import classify_balance  # noqa: E402
from gsmm.model_build.v02_models import chemistry_sha256, gpr_ast_sha256  # noqa: E402


MODEL_DIR = ROOT / "models/hx308/stage1/v0.2"
QA_DIR = ROOT / "reports/hx308-v02-model-qa"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _models():
    return {
        "full": load_json_model(MODEL_DIR / "iHX308-GENRE-v0.2-full.json"),
        "simulation_ready": load_json_model(
            MODEL_DIR / "iHX308-GEM-v0.2-simulation-ready.json"
        ),
        "high_confidence": load_json_model(
            MODEL_DIR / "iHX308-GEM-v0.2-high-confidence.json"
        ),
    }


def test_v02_manifest_binds_complete_canonical_and_derived_artifacts() -> None:
    manifest = json.loads((MODEL_DIR / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["technical_build_status"] == "PASS"
    assert manifest["release_status"] == "RELEASE_READY"
    assert manifest["release_blockers"] == []
    assert manifest["environment"]["cuda_required"] is False
    assert manifest["counts"]["full"]["reactions"] == 4073
    assert manifest["counts"]["simulation_ready"]["reactions"] == 3015
    assert manifest["counts"]["high_confidence"]["reactions"] == 15
    assert manifest["counts"]["membership_rows"] == 4073
    assert manifest["counts"]["delta_rows"] == 334
    assert manifest["counts"]["safe_carry_forward_rows"] == 4046
    assert manifest["counts"]["peroxisomal_new_active_reactions"] == 27
    assert manifest["counts"]["peroxisomal_exact_reuse_rows"] == 3
    assert manifest["counts"]["peroxisomal_formal_score_rows"] == 27
    assert manifest["counts"]["peroxisomal_formal_status_rows"] == 27
    assert manifest["counts"]["peroxisomal_unvalidated_gprs_retained"] == 0
    assert manifest["counts"]["annotation_enrichment_ledger_rows"] > 0
    assert manifest["counts"]["annotation_enrichment_deleted_reactions"] == 0
    assert manifest["counts"]["annotation_enrichment_deleted_metabolites"] == 0
    assert manifest["counts"]["annotation_enrichment_deleted_genes"] == 0
    assert manifest["counts"]["task_acceptance_rows"] == 51
    for relationship in manifest["canonical_derived_relationships"].values():
        for field in ("canonical_xml", "derived_json", "derived_mat"):
            assert (MODEL_DIR / relationship[field]).is_file()
            assert relationship[field] in manifest["artifacts"]
    for name, identity in manifest["artifacts"].items():
        path = MODEL_DIR / name
        assert path.stat().st_size == identity["bytes"]
        assert _sha256(path) == identity["sha256"]
    for name, identity in manifest["qa_artifacts"].items():
        path = QA_DIR / name
        assert path.stat().st_size == identity["bytes"]
        assert _sha256(path) == identity["sha256"]


def test_three_layer_sets_hashes_and_orphan_gene_cleanup() -> None:
    models = _models()
    identifiers = {
        layer: {reaction.id for reaction in model.reactions}
        for layer, model in models.items()
    }
    assert identifiers["high_confidence"] <= identifiers["simulation_ready"]
    assert identifiers["simulation_ready"] <= identifiers["full"]
    assert len(identifiers["full"]) == 4073
    assert len(identifiers["simulation_ready"]) == 3015
    assert len(identifiers["high_confidence"]) == 15
    assert all(gene.reactions for model in models.values() for gene in model.genes)
    for layer, model in models.items():
        assert model.annotation["hx308.version"] == "0.2"
        assert model.annotation["hx308.layer"] == layer
        assert model.annotation["hx308.build_status"] == (
            "technical_build_complete_release_status_in_manifest"
        )
        assert model.annotation["hx308.release_status_source"] == "manifest.json"
    for layer in ("simulation_ready", "high_confidence"):
        for reaction in models[layer].reactions:
            canonical = models["full"].reactions.get_by_id(reaction.id)
            assert chemistry_sha256(reaction) == chemistry_sha256(canonical)
            assert gpr_ast_sha256(reaction) == gpr_ast_sha256(canonical)
            assert reaction.bounds == canonical.bounds


def test_targeted_network_changes_and_pbox_activation_are_explicit() -> None:
    models = _models()
    full = models["full"]
    decisions = {
        row["reaction_id"]: row
        for row in _read_tsv(
            ROOT / "reports/hx308-v02-network-curation/reaction_chemistry_adjudications.tsv"
        )
    }
    for reaction_id, row in decisions.items():
        reaction = full.reactions.get_by_id(reaction_id)
        assert reaction.gene_reaction_rule == row["gpr_after"]
        assert chemistry_sha256(reaction) == row["chemistry_sha256"]
    assert full.reactions.get_by_id("AUR0732").reaction == "pe[c] + ser[c] --> ethla[c] + ps[c]"
    assert full.reactions.get_by_id("AUR0732").bounds == (0.0, 0.0)
    assert full.reactions.get_by_id("AUR1176").gene_reaction_rule == "A7740"
    assert full.reactions.get_by_id("AUR1176").bounds == (0.0, 1000.0)
    assert full.reactions.get_by_id("HXDRAFT_R11043_c").gene_reaction_rule == ""
    assert full.reactions.get_by_id("HXDRAFT_R11043_c").bounds == (0.0, 0.0)

    proposed_pbox = {
        row["reaction_id"]
        for row in _read_tsv(
            ROOT / "reports/hx308-v02-network-curation/peroxisomal_beta_oxidation_reactions.tsv"
        )
    }
    reuse_rows = _read_tsv(QA_DIR / "peroxisomal_exact_reuse_ledger.tsv")
    reused = {row["candidate_reaction_id"]: row for row in reuse_rows}
    added = proposed_pbox - set(reused)
    assert len(proposed_pbox) == 30
    assert len(added) == 27
    assert len(reused) == 3
    assert not set(reused).intersection(reaction.id for reaction in full.reactions)
    for reaction_id in added:
        reaction = full.reactions.get_by_id(reaction_id)
        assert reaction.bounds != (0.0, 0.0)
        assert reaction.gene_reaction_rule == ""
        assert classify_balance(reaction) == ("balanced", "balanced")
        sim_reaction = models["simulation_ready"].reactions.get_by_id(reaction_id)
        assert sim_reaction.bounds == reaction.bounds
        assert chemistry_sha256(sim_reaction) == chemistry_sha256(reaction)
    for candidate_id, row in reused.items():
        existing = full.reactions.get_by_id(row["existing_reaction_id"])
        assert existing.bounds != (0.0, 0.0)
        assert chemistry_sha256(existing) == row["chemistry_sha256"]
        assert candidate_id not in models["simulation_ready"].reactions

    score_rows = _read_tsv(QA_DIR / "peroxisomal_score_decision_ledger.tsv")
    status_rows = _read_tsv(QA_DIR / "peroxisomal_reaction_status_registry.tsv")
    assert len(score_rows) == len(status_rows) == 27
    assert {row["reaction_id"] for row in score_rows} == added
    assert {row["reaction_id"] for row in status_rows} == added
    assert all(row["A_species"] == "0" and row["R_species"] == "" for row in score_rows)
    assert all(row["score_grade"] == "C" for row in score_rows)
    assert all(float(row["C_reaction"]) == 0.65 for row in score_rows)
    assert all(0.45 <= float(row["S_reaction_final"]) < 0.75 for row in score_rows)
    assert {float(row["S_reaction_final"]) for row in score_rows} == {
        0.475, 0.4875, 0.5125
    }
    assert all(row["reviewer"] and row["review_date"] == "2026-07-18" for row in score_rows)
    assert all(row["final_gpr"] == "" for row in status_rows)
    assert all(row["gene_score_status"] == "applicable" for row in status_rows)
    assert all(row["gpr_gate_status"] == "incomplete" for row in status_rows)
    assert all(
        row["orphan_rule_status"]
        == "not_eligible_score_below_strict_orphan_threshold"
        for row in status_rows
    )
    assert all(
        row["activation_rule"] == "candidate_topology_completion"
        and row["simulation_status"] == "active"
        and row["hard_gate_status"] == "pass_explicit_model_decision"
        for row in status_rows
    )


def test_membership_registry_and_delta_ledger_are_complete_and_strict() -> None:
    membership = _read_tsv(MODEL_DIR / "model_membership_registry.tsv")
    assert len(membership) == 4073
    assert len({row["reaction_id"] for row in membership}) == len(membership)
    by_id = {row["reaction_id"]: row for row in membership}
    assert sum(row["in_simulation_ready"] == "true" for row in membership) == 3015
    assert sum(row["in_high_confidence"] == "true" for row in membership) == 15
    for reaction_id in ("AUR0732", "D9DSC180"):
        assert by_id[reaction_id]["full_bounds"] == "0,0"
        assert by_id[reaction_id]["evidence_status"] == "Candidate"
        assert by_id[reaction_id]["network_decision_id"]
    assert by_id["AUR1176"]["full_bounds"] == "0,1000"
    assert by_id["AUR1176"]["evidence_status"] == "Supported"
    assert by_id["AUR1176"]["gpr_canonical"] == "A7740"
    assert by_id["AUR1176"]["mass_waiver_category"] == (
        "generic_redox_carrier_stoichiometric_balance"
    )
    pbox_rows = [row for row in membership if row["reaction_id"].startswith("PBOX_")]
    assert len(pbox_rows) == 27
    assert all(row["in_full"] == "true" for row in pbox_rows)
    assert all(row["in_simulation_ready"] == "true" for row in pbox_rows)
    assert all(row["full_bounds"] != "0,0" for row in pbox_rows)
    assert all(row["evidence_status"] == "Candidate" for row in pbox_rows)
    assert all(row["gene_score_status"] == "applicable" for row in pbox_rows)
    assert all(row["gpr_gate_status"] == "incomplete" for row in pbox_rows)
    assert all(row["gpr_canonical"] == "" for row in pbox_rows)
    assert all(
        row["canonical_source"] == "v02_peroxisomal_formal_candidate_status"
        and row["status_source"]
        == "reports/hx308-v02-model-qa/peroxisomal_reaction_status_registry.tsv"
        and row["status_id"].startswith("PBOXSTAT")
        for row in pbox_rows
    )
    assert all(
        row["simulation_decision_basis"]
        == "scored_candidate_topology_completion_after_strict_task_and_network_gates"
        for row in pbox_rows
    )

    deltas = _read_tsv(QA_DIR / "v01_to_v02_delta_ledger.tsv")
    assert len(deltas) == 334
    assert len({row["delta_id"] for row in deltas}) == len(deltas)
    assert len({row["reaction_id"] for row in deltas}) == len(deltas)
    delta_by_id = {row["reaction_id"]: row for row in deltas}
    assert delta_by_id["AUR0732"]["change_types"] == "chemistry;gpr;bounds"
    assert "added_candidate" in delta_by_id["PBOX_C16_IMPORT"]["change_types"]
    assert delta_by_id["PBOX_C16_IMPORT"]["release_effect"] == (
        "new_active_candidate_after_explicit_network_gates"
    )
    assert all(row["release_effect"] for row in deltas)


def test_invariants_schemas_and_qa_support_release_without_fabrication() -> None:
    invariants = json.loads(
        (MODEL_DIR / "model_layer_invariants.json").read_text(encoding="utf-8")
    )
    assert invariants["status"] == "PASS"
    assert all(invariants["checks"].values())
    assert not invariants["chemistry_mismatches"]
    assert not invariants["gpr_mismatches"]
    assert not invariants["bounds_mismatches"]

    model_schema = json.loads(
        (MODEL_DIR / "model_bundle_schema.json").read_text(encoding="utf-8")
    )
    qa_schema = json.loads(
        (QA_DIR / "model_qa_schema.json").read_text(encoding="utf-8")
    )
    assert model_schema["tables"]["model_membership_registry.tsv"]["row_count"] == 4073
    assert {
        row["condition"]: row["to"] for row in model_schema["foreign_keys"]
    }["canonical_source=v02_peroxisomal_formal_candidate_status"] == (
        "reports/hx308-v02-model-qa/"
        "peroxisomal_reaction_status_registry.tsv.status_id"
    )
    assert qa_schema["tables"]["v01_to_v02_delta_ledger.tsv"]["row_count"] == 334
    assert qa_schema["tables"]["v02_task_acceptance_matrix.tsv"]["row_count"] == 51
    assert qa_schema["tables"]["peroxisomal_score_decision_ledger.tsv"]["row_count"] == 27
    assert qa_schema["tables"]["peroxisomal_reaction_status_registry.tsv"]["row_count"] == 27
    assert qa_schema["tables"]["annotation_enrichment_ledger.tsv"]["row_count"] > 0

    qa = json.loads((QA_DIR / "v02_model_qa_summary.json").read_text(encoding="utf-8"))
    assert qa["technical_build_status"] == "PASS"
    assert qa["release_status"] == "RELEASE_READY"
    assert qa["release_blockers"] == []
    assert qa["sbml_statuses"] == {
        "full": "PASS", "simulation_ready": "PASS", "high_confidence": "PASS"
    }
    assert qa["full_simulation_required_task_blocker_count"] == 0
    assert all(not values for values in qa["active_ordinary_unbalanced_reactions"].values())
    assert qa["energy_cycle_status"] == "PASS"
    assert qa["default_medium"] == {
        "condition_id": "HX308_seed_v2",
        "exchange_count": 42,
        "source": "config/hx308_v02_task_bindings.tsv:GROWTH_HX308_SEED_V2",
    }
    assert qa["memote_status"] == "completed_bound_to_current_models"
    assert all(
        row["status"] == "completed_bound_to_current_model"
        for row in qa["memote_runs"].values()
    )
    assert all(
        row["artifact_hashes_verified"] is True
        for row in qa["memote_runs"].values()
    )
    assert qa["memote_baseline_comparison"]["strictly_exceeds_v01"] is True
    assert qa["memote_baseline_comparison"]["v02_simulation_ready_total_score"] > (
        qa["memote_baseline_comparison"]["v01_frozen_total_score"]
    )
    assert qa["memote_external_target"]["passes"] is True
    assert qa["memote_external_target"]["observed_total_score"] >= (
        qa["memote_external_target"]["required_total_score"]
    )
    assert qa["annotation_enrichment"]["status"] == "PASS"
    assert qa["annotation_enrichment"]["deleted_entity_counts"] == {
        "reactions": 0, "metabolites": 0, "genes": 0
    }
    assert qa["annotation_enrichment"]["chemistry_changes"] == 0
    assert qa["annotation_enrichment"]["bound_changes"] == 0
    assert qa["annotation_enrichment"]["gpr_changes"] == 0
    assert qa["release_comparison"]["strictly_better_for_v02_acceptance_scope"] is True
    assert all(qa["release_comparison"]["acceptance_gates"].values())
    assert qa["peroxisomal_resolution"] == {
        "new_active_reaction_count": 27,
        "exact_existing_reaction_reuse_count": 3,
        "evidence_grade_policy": (
            "Candidate grade retained independently of active simulation state"
        ),
        "formal_score_row_count": 27,
        "formal_status_row_count": 27,
        "reaction_score_range": [0.475, 0.5125],
        "reaction_coverage": [0.65],
        "activation_rule": "candidate_topology_completion",
        "strict_orphan_claimed": False,
        "unvalidated_gpr_retained_count": 0,
        "formal_gate_status": "PASS",
    }

    matrix = _read_tsv(QA_DIR / "v02_task_acceptance_matrix.tsv")
    assert len(matrix) == 51
    assert len({(row["model_scope"], row["task_id"]) for row in matrix}) == 51
    full_and_sim = [
        row for row in matrix
        if row["model_scope"] != "iHX308-GEM-v0.2-high-confidence"
    ]
    assert sum(row["status"] == "PASS" for row in full_and_sim) == 34
    assert sum(row["status"] == "FAIL" for row in full_and_sim) == 0
    assert sum(row["status"] == "NOT_CONFIGURED" for row in full_and_sim) == 0
    assert all(
        row["release_interpretation"] == "satisfied"
        for row in full_and_sim
    )
    high_confidence = [
        row for row in matrix
        if row["model_scope"] == "iHX308-GEM-v0.2-high-confidence"
    ]
    assert len(high_confidence) == 17
    assert all(row["status"] == "NOT_CONFIGURED" for row in high_confidence)
    assert all(
        row["release_interpretation"] == "declared_high_confidence_capability_loss"
        for row in high_confidence
    )


def test_simulation_ready_is_immediately_usable_and_strictly_better_than_v01() -> None:
    model = _models()["simulation_ready"]
    solution = model.optimize()
    assert solution.status == "optimal"
    assert solution.objective_value > 1e-6
    assert len(model.medium) == 42

    comparison = json.loads(
        (QA_DIR / "v01_v02_release_comparison.json").read_text(encoding="utf-8")
    )
    assert comparison["release_status"] == "RELEASE_READY"
    assert comparison["strictly_better_for_v02_acceptance_scope"] is True
    assert comparison["v01"]["task_status_counts"] == {
        "PASS": 10, "FAIL": 0, "ERROR": 0, "NOT_CONFIGURED": 7
    }
    assert comparison["v02"]["task_status_counts"] == {
        "PASS": 17, "FAIL": 0, "ERROR": 0, "NOT_CONFIGURED": 0
    }
    assert comparison["v02"]["memote_total_score"] > comparison["v01"][
        "memote_total_score"
    ]
    assert comparison["external_memote_target"]["observed_margin"] >= 0.01
    assert comparison["v02"]["operational_energy_cycle_count"] == 0
    sections = comparison["memote_section_comparison"]
    assert sections["consistency"]["delta"] > 0
    assert sections["annotation_gene"]["delta"] == 0
    assert sections["annotation_met"]["delta"] > 0
    assert sections["annotation_rxn"]["delta"] > 0
    assert sections["annotation_sbo"]["delta"] < 0
    assert all(section["interpretation"] for section in sections.values())


def test_beta_oxidation_acceptance_requires_full_routes_without_bypasses() -> None:
    matrix = _read_tsv(QA_DIR / "v02_task_acceptance_matrix.tsv")
    rows = {
        row["task_id"]: row
        for row in matrix
        if row["model_scope"] == "iHX308-GEM-v0.2-simulation-ready"
        and row["task_id"] in {
            "BETA_OXIDATION_PEROXISOME",
            "BETA_OXIDATION_MITOCHONDRION",
        }
    }
    assert set(rows) == {
        "BETA_OXIDATION_PEROXISOME",
        "BETA_OXIDATION_MITOCHONDRION",
    }
    for row in rows.values():
        assert row["status"] == "PASS"
        target_results = json.loads(row["target_results_json"])
        assert len(target_results) == 1
        result = target_results[0]
        assert 0.95 <= result["carbon_recovery_fraction"] <= 1.0 + 1e-9
        assert result["net_product_fluxes"]["ac[c]"] >= 1e-6
        assert result["required_reaction_fluxes"]
        assert all(
            flux >= 1e-6 - 1e-9
            for flux in result["required_reaction_fluxes"].values()
        )
        assert all(
            flux <= -1e-6 + 1e-9
            for flux in result["required_reverse_reaction_fluxes"].values()
        )
        assert all(
            abs(flux) <= 1e-6 + 1e-9
            for flux in result["forbidden_reaction_fluxes"].values()
        )
        assert all(
            flux >= -1e-9
            for flux in result["forbidden_uptake_fluxes"].values()
        )


def test_mat_headers_are_deterministic_and_no_restricted_payload_is_present() -> None:
    for path in MODEL_DIR.glob("*.mat"):
        assert path.read_bytes()[:116].rstrip().endswith(b"1970-01-01 00:00:00 UTC")
    mat_models = {
        "full": load_matlab_model(MODEL_DIR / "iHX308-GENRE-v0.2-full.mat"),
        "simulation_ready": load_matlab_model(
            MODEL_DIR / "iHX308-GEM-v0.2-simulation-ready.mat"
        ),
        "high_confidence": load_matlab_model(
            MODEL_DIR / "iHX308-GEM-v0.2-high-confidence.mat"
        ),
    }
    assert {layer: len(model.reactions) for layer, model in mat_models.items()} == {
        "full": 4073,
        "simulation_ready": 3015,
        "high_confidence": 15,
    }
    mat_solution = mat_models["simulation_ready"].optimize()
    assert mat_solution.status == "optimal"
    assert mat_solution.objective_value > 1e-6
    forbidden_names = {"license", "licensed_package", "holder", "sequence", "fasta"}
    artifact_names = {
        path.name.lower()
        for directory in (MODEL_DIR, QA_DIR)
        for path in directory.iterdir()
        if path.is_file()
    }
    assert not any(
        token in name for token in forbidden_names for name in artifact_names
    )
