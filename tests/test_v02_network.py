from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest
from cobra.io import load_json_model


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import gsmm.model_build.v02_network as v02_network  # noqa: E402
from gsmm.model_build.v02_network import build_reaction_decisions, read_tsv  # noqa: E402


OUT = ROOT / "reports/hx308-v02-network-curation"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def test_public_sequence_evidence_is_hash_only_and_scope_limited() -> None:
    rows = {row["evidence_id"]: row for row in read_tsv(OUT / "public_reference_alignments.tsv")}
    assert set(rows) == {"PREF001", "PREF002"}
    t66 = rows["PREF001"]
    assert t66["hx308_gene_id"] == "A7740"
    assert t66["observation_status"] == "support"
    assert float(t66["percent_identity"]) == 85.6
    assert float(t66["reference_coverage_pct"]) > 93
    assert "C18:0-to-oleate" in t66["prohibited_inference"]
    ole1 = rows["PREF002"]
    assert ole1["observation_status"] == "fragment_only"
    assert float(ole1["reference_coverage_pct"]) < 20
    assert "cannot establish" in ole1["prohibited_inference"]
    assert "sequence" not in rows["PREF001"]
    assert all(
        "sequence" not in field.lower()
        or field.endswith("sha256")
        or field.endswith("validation")
        for field in rows["PREF001"]
    )
    assert all(len(row["reference_sequence_sha256"]) == 64 for row in rows.values())


def test_false_gprs_are_removed_without_substrate_overreach() -> None:
    rows = read_tsv(OUT / "gene_reaction_corrections.tsv")
    by_pair = {(row["reaction_id"], row["gene_id"]): row for row in rows}
    assert len(rows) == 10
    assert by_pair[("AUR1176", "A8249")]["decision"] == "remove_false_gpr"
    assert by_pair[("AUR1176", "A8249")]["eggnog_ko_ids"] == "K22377"
    assert by_pair[("AUR1176", "A8249")]["tmbed_alpha_tm_count"] == "0"
    assert by_pair[("AUR1176", "A7740")]["supported_substrate_scope"] == "C16:0-to-C16:1(n-7)"
    assert by_pair[("AUR1176", "A7740")]["evidence_status"] == "Candidate"
    assert int(by_pair[("AUR1176", "A7740")]["tmbed_alpha_tm_count"]) >= 4
    assert by_pair[("HXDRAFT_R11043_c", "A7740")]["decision"] == "remove_substrate_unsupported_gpr"
    assert by_pair[("AUR0732", "A6271")]["decision"] == "retain_as_sole_compatible_candidate_gpr"
    assert by_pair[("AUR0732", "A6271")]["evidence_status"] == "Candidate"
    assert int(by_pair[("AUR0732", "A6271")]["tmbed_alpha_tm_count"]) >= 8
    assert int(by_pair[("AUR0732", "A7909")]["protein_length"]) == 66


def test_reaction_adjudications_are_balanced_and_keep_c18_closed() -> None:
    rows = {row["reaction_id"]: row for row in read_tsv(OUT / "reaction_chemistry_adjudications.tsv")}
    assert set(rows) == {
        "AUR0732", "AUR1176", "D9DSC180",
        "HXDRAFT_R11043_c", "HXDRAFT_R11044_c",
    }
    assert rows["AUR0732"]["bounds_after"] == "0,0"
    assert rows["AUR0732"]["gpr_after"] == "A6271"
    left, separator, right = rows["AUR0732"]["equation_after"].partition(" --> ")
    assert separator
    assert set(left.split(" + ")) == {"pe[c]", "ser[c]"}
    assert set(right.split(" + ")) == {"ethla[c]", "ps[c]"}
    assert rows["AUR0732"]["evidence_status"] == "Candidate"
    assert rows["AUR0732"]["gpr_gate_status"] == "incomplete"
    assert rows["AUR0732"]["gpr_gate_detail"] == "pending_formal_score_and_localization_adjudication"
    assert rows["AUR0732"]["proposed_simulation_status"] == "inactive_retained"
    assert rows["AUR0732"]["mass_balance_after"] == "balanced"
    assert rows["AUR1176"]["gpr_before"] == "A8249"
    assert rows["AUR1176"]["gpr_after"] == "A7740"
    assert rows["AUR1176"]["bounds_after"] == "0,0"
    assert rows["AUR1176"]["evidence_status"] == "Candidate"
    assert rows["AUR1176"]["gpr_gate_status"] == "incomplete"
    assert rows["AUR1176"]["gpr_gate_detail"] == "pending_formal_score_and_localization_adjudication"
    assert rows["AUR1176"]["proposed_simulation_status"] == "inactive_retained"
    assert rows["AUR1176"]["mass_balance_after"] == "balanced"
    assert rows["D9DSC180"]["bounds_after"] == "0,0"
    assert rows["D9DSC180"]["gpr_after"] == ""
    assert "c180coa[c]" in rows["D9DSC180"]["equation_after"]
    assert "ics_" not in rows["D9DSC180"]["equation_after"]
    assert rows["D9DSC180"]["network_safety_gate"] == "not_run_inactive_candidate"
    assert all(row["bounds_after"] == "0,0" for row in rows.values())
    assert all(row["gpr_gate_status"] != "pass" for row in rows.values())
    assert all(row["formal_score_decision_ids"] == "" for row in rows.values())
    assert all(row["formal_reaction_status_id"] == "" for row in rows.values())
    assert all(row["manual_reaction_decision_id"] == "" for row in rows.values())
    assert all(row["network_safety_gate"] == "not_run_inactive_candidate" for row in rows.values())
    for identifier in ("HXDRAFT_R11043_c", "HXDRAFT_R11044_c"):
        assert rows[identifier]["bounds_after"] == "0,0"
        assert rows[identifier]["gpr_after"] == ""


def test_reaction_builder_rejects_unreviewed_gpr_pass_active_or_open_inactive() -> None:
    model = load_json_model(
        ROOT / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    )
    source = read_tsv(ROOT / "config/hx308_v02_network_reaction_decisions.tsv")[0]

    unaccepted_score = dict(source)
    unaccepted_score["gpr_gate_status"] = "pass"
    unaccepted_score["formal_score_decision_ids"] = "SDEC003424"
    with pytest.raises(ValueError, match="not manually accepted"):
        build_reaction_decisions(ROOT, model, [unaccepted_score])

    open_inactive = dict(source)
    open_inactive["proposed_upper_bound"] = "1000"
    with pytest.raises(ValueError, match="non-active reaction must have zero bounds"):
        build_reaction_decisions(ROOT, model, [open_inactive])

    unknown_status = dict(source)
    unknown_status["proposed_simulation_status"] = "bogus"
    unknown_status["proposed_upper_bound"] = "1000"
    with pytest.raises(ValueError, match="invalid simulation status"):
        build_reaction_decisions(ROOT, model, [unknown_status])

    empty_gpr_pass = dict(source)
    empty_gpr_pass.update({
        "proposed_gpr": "",
        "gpr_gate_status": "pass",
        "gpr_gate_detail": "",
        "formal_score_decision_ids": "SDEC003424",
    })
    with pytest.raises(ValueError, match="GPR pass requires a nonempty GPR"):
        build_reaction_decisions(ROOT, model, [empty_gpr_pass])

    false_modeling_construct = dict(source)
    false_modeling_construct.update({
        "proposed_gpr": "",
        "gene_score_status": "not_applicable",
        "gpr_gate_status": "not_applicable",
        "gpr_gate_detail": "",
        "gpr_not_applicable_reason": "modeling_construct",
    })
    with pytest.raises(ValueError, match="lacks a passed role gate"):
        build_reaction_decisions(ROOT, model, [false_modeling_construct])


@pytest.mark.parametrize(
    "gate_field",
    [
        "identity_gate", "mass_gate", "charge_gate", "direction_gate",
        "compartment_gate", "transport_gate", "complex_gate",
        "network_safety_gate", "gpr_gate_status",
    ],
)
def test_active_reaction_rejects_each_incomplete_hard_gate(gate_field: str) -> None:
    model = load_json_model(
        ROOT / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    )
    row = dict(read_tsv(ROOT / "config/hx308_v02_network_reaction_decisions.tsv")[0])
    row.update({
        "evidence_status": "Supported",
        "gpr_gate_status": "pass",
        "formal_score_decision_ids": "SDEC003424",
        "proposed_simulation_status": "active",
        "proposed_upper_bound": "1000",
        "identity_gate": "pass",
        "mass_gate": "pass",
        "charge_gate": "pass",
        "direction_gate": "pass",
        "compartment_gate": "pass",
        "transport_gate": "pass",
        "complex_gate": "pass",
        "network_safety_gate": "pass",
    })
    row[gate_field] = "incomplete" if gate_field == "gpr_gate_status" else "pending_test"
    with pytest.raises(ValueError, match="active reaction has incomplete hard gates"):
        build_reaction_decisions(ROOT, model, [row])


def test_active_reaction_cannot_bypass_gene_or_evidence_axes() -> None:
    model = load_json_model(
        ROOT / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    )
    source = read_tsv(ROOT / "config/hx308_v02_network_reaction_decisions.tsv")[0]
    active = dict(source)
    active.update({
        "evidence_status": "Supported",
        "proposed_simulation_status": "active",
        "proposed_upper_bound": "1000",
        "identity_gate": "pass",
        "mass_gate": "pass",
        "charge_gate": "pass",
        "direction_gate": "pass",
        "compartment_gate": "pass",
        "transport_gate": "pass",
        "complex_gate": "pass",
        "network_safety_gate": "pass",
    })

    mislabeled_gene_axis = dict(active)
    mislabeled_gene_axis["gene_score_status"] = "not_applicable"
    with pytest.raises(ValueError, match="nonempty GPR requires gene_score_status=applicable"):
        build_reaction_decisions(ROOT, model, [mislabeled_gene_axis])

    candidate_active = dict(active)
    candidate_active["evidence_status"] = "Candidate"
    with pytest.raises(ValueError, match="Candidate reaction must remain inactive retained"):
        build_reaction_decisions(ROOT, model, [candidate_active])


def test_active_reaction_requires_formal_reaction_and_manual_approval(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    model = load_json_model(
        ROOT / "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json"
    )
    original_read_tsv = v02_network.read_tsv

    def accepted_score_fixture(path: Path) -> list[dict[str, str]]:
        rows = original_read_tsv(path)
        if path.name == "score_decision_ledger.tsv":
            rows = [dict(row) for row in rows]
            score = next(row for row in rows if row["decision_id"] == "SDEC003424")
            score.update({
                "manual_decision": "accepted",
                "reviewer": "test-reviewer",
                "review_date": "2026-07-17",
            })
        return rows

    monkeypatch.setattr(v02_network, "read_tsv", accepted_score_fixture)
    missing_reaction_approval = dict(
        read_tsv(ROOT / "config/hx308_v02_network_reaction_decisions.tsv")[0]
    )
    missing_reaction_approval.update({
        "evidence_status": "Supported",
        "gpr_gate_status": "pass",
        "gpr_gate_detail": "",
        "formal_score_decision_ids": "SDEC003424",
        "proposed_simulation_status": "active",
        "proposed_upper_bound": "1000",
        "identity_gate": "pass",
        "mass_gate": "pass",
        "charge_gate": "pass",
        "direction_gate": "pass",
        "compartment_gate": "pass",
        "transport_gate": "pass",
        "complex_gate": "pass",
        "network_safety_gate": "pass",
    })
    with pytest.raises(ValueError, match="active reaction lacks a formal reaction status"):
        build_reaction_decisions(ROOT, model, [missing_reaction_approval])


def test_peroxisomal_design_is_complete_balanced_and_has_no_shortcut() -> None:
    metabolites = read_tsv(OUT / "peroxisomal_beta_oxidation_metabolites.tsv")
    reactions = read_tsv(OUT / "peroxisomal_beta_oxidation_reactions.tsv")
    assert len(metabolites) == 29
    assert len({row["metabolite_id"] for row in metabolites}) == 29
    assert len(reactions) == 30
    assert len({row["reaction_id"] for row in reactions}) == 30
    assert all(row["mass_balance"] == "balanced" for row in reactions)
    assert all(row["evidence_status"] == "Candidate" for row in reactions)
    assert all(row["proposed_simulation_status"] == "inactive_retained" for row in reactions)
    assert all(row["lower_bound"] == "0" and row["upper_bound"] == "0" for row in reactions)
    assert all(row["design_direction"] == "forward_irreversible" for row in reactions)
    assert all(row["network_safety_gate"] == "not_run_inactive_candidate" for row in reactions)
    assert all(row["gpr_gate_status"] == "incomplete" for row in reactions)
    assert all(
        row["gpr_gate_detail"] == "pending_formal_score_and_substrate_adjudication"
        for row in reactions if row["gpr"]
    )
    roles = Counter(row["reaction_role"] for row in reactions)
    assert roles == {
        "transport": 1,
        "entry_activation": 1,
        "oxidation": 7,
        "hydration": 7,
        "dehydrogenation": 7,
        "thiolysis": 7,
    }
    cycles = Counter(row["chain_length"] for row in reactions if row["reaction_role"] in {
        "oxidation", "hydration", "dehydrogenation", "thiolysis"
    })
    assert cycles == {str(chain): 4 for chain in (16, 14, 12, 10, 8, 6, 4)}
    final = next(row for row in reactions if row["reaction_id"] == "PBOX_C4_ACACT")
    assert "2 accoa[x]" in final["equation"]
    transport = next(row for row in reactions if row["reaction_id"] == "PBOX_C16_IMPORT")
    assert transport["gpr"] == ""
    assert transport["evidence_status"] == "Candidate"
    assert transport["gpr_gate_status"] == "incomplete"
    assert transport["gpr_gate_detail"] == "no_gene_or_orphan_approval"


def test_blueprint_adjudication_covers_every_step_and_preserves_blockers() -> None:
    rows = {row["blueprint_id"]: row for row in read_tsv(OUT / "blueprint_gate_adjudications.tsv")}
    assert len(rows) == 41
    assert rows["LIP020"]["adjudication_status"] == "chemistry_direction_candidate_gpr_ready"
    assert rows["LIP020"]["proposed_simulation_action"] == "keep_inactive_pending_evidence_and_network_gates"
    assert rows["LIP026"]["adjudication_status"] == "chain_specific_chemistry_design_ready"
    assert len(rows["LIP026"]["proposed_reaction_ids"].split(";")) == 30
    assert rows["LIP026"]["proposed_simulation_action"] == "keep_inactive_pending_evidence_and_network_gates"
    assert rows["LIP032"]["adjudication_status"] == "chemistry_ready_gene_blocked"
    assert rows["LIP032"]["proposed_simulation_action"] == "keep_inactive"
    assert rows["LIP010"]["required_for_v02"] == "false"
    represented = [row for row in rows.values() if row["completion_status_before"] != "network_gap"]
    assert represented
    assert all(
        row["adjudication_status"] == "represented_requires_reaction_level_hard_gate_review"
        for row in represented
    )


def test_schema_manifest_and_rebuild_are_reproducible(tmp_path: Path) -> None:
    schema = json.loads((OUT / "network_curation_schema.json").read_text())
    manifest = json.loads((OUT / "network_curation_manifest.json").read_text())
    assert schema["tables"]["peroxisomal_beta_oxidation_reactions.tsv"]["row_count"] == 30
    assert manifest["qa_status"] == "PASS_WITH_DECLARED_NETWORK_EVIDENCE_GAPS"
    assert manifest["claims"]["a8249_is_delta9_desaturase"] is False
    assert manifest["claims"]["a7740_supports_c16_delta9"] is True
    assert manifest["claims"]["a7740_supports_c18_delta9"] is False
    assert manifest["claims"]["a7740_aur1176_gpr_gate_completed"] is False
    assert manifest["claims"]["a6271_aur0732_gpr_gate_completed"] is False
    assert manifest["claims"]["corrected_existing_reactions_active"] is False
    assert manifest["claims"]["peroxisomal_chemistry_design_balanced"] is True
    assert manifest["claims"]["peroxisomal_gpr_gate_completed"] is False
    assert manifest["claims"]["peroxisomal_reactions_active"] is False
    assert manifest["claims"]["network_safety_completed"] is False
    assert manifest["environment"]["cuda_required"] is False

    rebuilt = tmp_path / "network-curation"
    subprocess.run(
        [
            str(ROOT / ".venv/modeling/bin/python"),
            str(ROOT / "scripts/build_hx308_v02_network_curation.py"),
            "--output",
            str(rebuilt),
        ],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    for name, metadata in manifest["artifacts"].items():
        assert _sha256(rebuilt / name) == metadata["sha256"]
