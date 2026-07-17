from __future__ import annotations

from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.chemistry_repair import (  # noqa: E402
    build_chemistry_repair,
    write_chemistry_repair_bundle,
)


def _fixture_model(reaction_id: str = "R_FIX"):
    from cobra import Metabolite, Model, Reaction

    model = Model("chemistry_repair_fixture")
    a = Metabolite("old_a[c]", formula="C", charge=0, compartment="c")
    b = Metabolite("old_b[c]", formula="C", charge=0, compartment="c")
    a.annotation["kegg.compound"] = "C10001"
    b.annotation["kegg.compound"] = "C10002"
    reaction = Reaction(reaction_id)
    reaction.add_metabolites({a: -1, b: 1})
    reaction.bounds = (0, 0)
    reaction.annotation.update({
        "hx308.simulation_active": "false",
        "hx308.union_source_model": "iCS1079",
        "hx308.union_source_reaction_id": reaction_id,
        "hx308.union_cluster_id": "RC_FIX",
        "hx308.gpr_completeness": "complete_or_supported_branch_GPR",
    })
    model.add_reactions([reaction])
    return model


def _inputs(reaction_id: str = "R_FIX") -> dict:
    compounds = [
        {
            "id": "cpd10001", "name": "A", "formula": "C", "charge": "0",
            "aliases": "KEGG: C10001|BiGG: old_a", "is_obsolete": "0",
        },
        {
            "id": "cpd10002", "name": "B", "formula": "C", "charge": "0",
            "aliases": "KEGG: C10002|BiGG: old_b", "is_obsolete": "0",
        },
    ]
    reactions = [{
        "id": "rxn10001", "status": "OK", "is_obsolete": "0",
        "aliases": f"BiGG: {reaction_id}",
        "stoichiometry": '-1:cpd10001:0:"A";1:cpd10002:0:"B"',
        "reversibility": ">",
    }]
    templates = [{
        "reaction_cluster_id": "RC_FIX", "template_model": "iCS1079",
        "template_reaction_id": reaction_id, "reversible": "false",
        "compartments": "c", "ec_numbers": "1.1.1.1",
        "bigg_reaction_ids": "", "chemistry_signature": "-1*C10001;1*C10002",
    }]
    ledger = [{
        "model_reaction_id": reaction_id, "proposed_gpr": "A1",
        "gpr_status": "candidate_genes_boolean_unresolved",
        "review_status": "draft_complete_curated",
    }]
    return {
        "template_rows": templates,
        "reconstruction_ledger_rows": ledger,
        "modelseed_reaction_rows": reactions,
        "modelseed_compound_rows": compounds,
        "rhea_records": {},
        "rhea2ec_rows": [],
    }


def test_exact_alias_full_parity_repairs_but_does_not_claim_validation() -> None:
    result = build_chemistry_repair(
        _fixture_model(), **_inputs(), eligible_reaction_ids={"R_FIX"},
        reactivation_candidate_ids={"R_FIX"},
    )
    assert len(result.decisions) == 1
    decision = result.decisions[0]
    assert decision["chemistry_decision"] == "repaired_exact_database_chemistry"
    assert decision["candidate_route"] == (
        "exact_BiGG_reaction_alias_core_parity_full_candidate_retained"
    )
    assert decision["gpr_gate"] == "PASS_complete_audited_GPR"
    assert decision["direction_prior"] == ">"
    assert decision["recommended_bounds"] == "0;1000"
    assert decision["reactivation_decision"] == "pending_direction_energy_task_validation"
    repaired = result.full_genre.reactions.get_by_id("R_FIX")
    assert repaired.bounds == (0, 0)
    assert repaired.gene_reaction_rule == ""
    assert repaired.annotation["hx308.proposed_reactivation_gpr"] == "A1"
    assert {metabolite.id for metabolite in repaired.metabolites} == {
        "ms_cpd10001[c]", "ms_cpd10002[c]",
    }
    assert result.full_genre.id == "iHX308_GENRE_v0_1_chemistry_repaired"
    assert result.simulation_ready.id == "chemistry_repair_fixture"
    assert "R_FIX" not in result.simulation_ready.reactions
    assert result.summary["policy"]["energy_and_task_validation_claimed"] is False


def test_every_disabled_reaction_gets_one_unique_decision() -> None:
    from cobra import Metabolite, Reaction

    model = _fixture_model()
    metabolite = Metabolite("unknown[c]", formula="H2", charge=0, compartment="c")
    unresolved = Reaction("R_UNRESOLVED")
    unresolved.add_metabolites({metabolite: -1})
    unresolved.bounds = (0, 0)
    unresolved.annotation["hx308.simulation_active"] = "false"
    model.add_reactions([unresolved])
    result = build_chemistry_repair(
        model, **_inputs(), eligible_reaction_ids={"R_FIX"},
        reactivation_candidate_ids={"R_FIX"},
    )
    assert len(result.decisions) == 2
    assert {row["reaction_id"] for row in result.decisions} == {"R_FIX", "R_UNRESOLVED"}
    unresolved_row = next(row for row in result.decisions if row["reaction_id"] == "R_UNRESOLVED")
    assert unresolved_row["chemistry_decision"] == "unresolved_retained_disabled"


def test_ambiguous_participant_identity_blocks_automatic_repair() -> None:
    inputs = _inputs()
    inputs["modelseed_compound_rows"].append({
        "id": "cpd19999", "name": "ambiguous A", "formula": "C", "charge": "0",
        "aliases": "KEGG: C10001", "is_obsolete": "0",
    })
    result = build_chemistry_repair(
        _fixture_model(), **inputs, eligible_reaction_ids={"R_FIX"},
        reactivation_candidate_ids={"R_FIX"},
    )
    decision = result.decisions[0]
    assert decision["chemistry_decision"] == "unresolved_retained_disabled"
    assert "ambiguous" in decision["reason_codes"]


def test_validated_reactivation_is_restricted_to_audited_safe_set() -> None:
    with pytest.raises(ValueError, match="exceed"):
        build_chemistry_repair(
            _fixture_model(), **_inputs(), eligible_reaction_ids={"R_FIX"},
            reactivation_candidate_ids=set(), validated_reactivation_ids={"R_FIX"},
        )


def test_standardized_active_duplicate_is_resolved_without_reactivation() -> None:
    from cobra import Metabolite, Reaction

    model = _fixture_model()
    active_a = Metabolite("active_a[c]", formula="C", charge=0, compartment="c")
    active_b = Metabolite("active_b[c]", formula="C", charge=0, compartment="c")
    active_a.annotation["seed.compound"] = "cpd10001"
    active_b.annotation["seed.compound"] = "cpd10002"
    active = Reaction("R_ACTIVE")
    active.add_metabolites({active_a: -1, active_b: 1})
    active.bounds = (0, 1000)
    active.annotation["hx308.simulation_active"] = "true"
    model.add_reactions([active])
    result = build_chemistry_repair(
        model, **_inputs(), eligible_reaction_ids={"R_FIX"},
        reactivation_candidate_ids={"R_FIX"},
    )
    decision = result.decisions[0]
    assert decision["chemistry_decision"] == (
        "chemistry_resolved_redundant_after_standardization"
    )
    assert decision["duplicate_gate"] == "RESOLVED_redundant_with_active:R_ACTIVE"
    unresolved = result.full_genre.reactions.get_by_id("R_FIX")
    assert {metabolite.id for metabolite in unresolved.metabolites} == {
        "old_a[c]", "old_b[c]",
    }
    assert unresolved.bounds == (0, 0)
    assert "R_FIX" not in result.simulation_ready.reactions
    assert result.summary["chemistry_resolved_redundant"] == 1


def test_pfa_pks_granularity_never_passes_gpr_gate() -> None:
    reaction_id = "KSKRDHER_FIX"
    inputs = _inputs(reaction_id)
    inputs["reconstruction_ledger_rows"][0]["gpr_status"] = (
        "candidate_genes_boolean_unresolved_Pfa_PKS_granularity"
    )
    result = build_chemistry_repair(
        _fixture_model(reaction_id), **inputs,
        eligible_reaction_ids={reaction_id},
        reactivation_candidate_ids={reaction_id},
    )
    decision = result.decisions[0]
    assert decision["chemistry_decision"] == "repaired_exact_database_chemistry"
    assert decision["pfa_pks_gate"] == "FAIL_Pfa_PKS_granularity_conflict"
    assert decision["gpr_gate"].startswith("FAIL")
    assert decision["reactivation_decision"] == "chemistry_only_GPR_blocked"


def test_incomplete_candidate_rule_does_not_weaken_complete_complex_gpr() -> None:
    inputs = _inputs()
    inputs["reconstruction_ledger_rows"] = [
        {
            "model_reaction_id": "R_FIX", "proposed_gpr": "A1 and A2",
            "gpr_status": "candidate_genes_boolean_unresolved",
            "review_status": "draft_complete_curated",
        },
        {
            "model_reaction_id": "R_FIX", "proposed_gpr": "A1",
            "gpr_status": "candidate_genes_boolean_unresolved",
            "review_status": "draft_confidence2_no_template_boolean_rule",
        },
    ]
    result = build_chemistry_repair(
        _fixture_model(), **inputs, eligible_reaction_ids={"R_FIX"},
        reactivation_candidate_ids={"R_FIX"},
    )
    assert result.decisions[0]["proposed_gpr"] == "A1 and A2"


def test_bundle_writer_replaces_complete_directory_atomically(tmp_path: Path) -> None:
    result = build_chemistry_repair(
        _fixture_model(), **_inputs(), eligible_reaction_ids={"R_FIX"},
        reactivation_candidate_ids={"R_FIX"},
    )
    output = tmp_path / "bundle"
    output.mkdir()
    (output / "stale.txt").write_text("stale", encoding="utf-8")
    manifest = write_chemistry_repair_bundle(output, result)
    assert not (output / "stale.txt").exists()
    assert (output / "chemistry_repair_decisions.tsv").is_file()
    assert (output / "iHX308-GENRE-v0.1-chemistry-repaired.xml").is_file()
    assert (output / "iHX308-GEM-v0.1-chemistry-repair-simulation-ready.xml").is_file()
    assert (output / "manifest.json").is_file()
    assert len(manifest["files"]) == 6
