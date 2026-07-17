from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest
from cobra import Metabolite, Model, Reaction
from cobra.io import write_sbml_model


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_references import (  # noqa: E402
    REGISTRY_FIELDS,
    _balance_counts,
    _download,
    _extract_zip_member,
    _phototrophic_exclusions,
    audit_reference,
    build_reference_library,
    evaluate_bundle_qa,
    load_compartment_exclusion_policy,
    load_module_patterns,
    materialize_sources,
    read_tsv,
    sha256,
    single_line,
    validate_source_config,
)


def configured_sources() -> list[dict[str, str]]:
    return read_tsv(ROOT / "config/hx308_v02_reference_sources.tsv")


def test_reference_source_freeze_has_explicit_versions_scopes_and_gates() -> None:
    rows = configured_sources()
    validate_source_config(rows)
    by_id = {row["reference_id"]: row for row in rows}

    assert len(rows) == 15
    assert by_id["iSO1949"]["doi"] == "10.5281/zenodo.10658527"
    assert by_id["Yeast9"]["selected_version"] == "v9.1.0"
    assert len(by_id["Yeast9"]["commit"]) == 40
    assert by_id["iYali5"]["source_family"] == by_id["eciYali5"]["source_family"]
    assert "kcat_values" in by_id["eciYali5"]["forbidden_transfer"]
    assert by_id["iRhto1120C"]["sha256"] == (
        "27fb123633fdb66f22239a66042804a3c343f16c0fe20eb9dd37db490e11f559"
    )
    assert by_id["iRhto1120N"]["sha256"] == (
        "7839275c19580a6cee36316360e380d9050f2e794fe2c5f2f4c8beae80b36197"
    )
    assert by_id["iRhto1120C"]["source_family"] == by_id["iRhto1120N"]["source_family"]
    assert by_id["rhtoGEM"]["doi"] == "10.1002/bit.27162"
    assert by_id["AlphaGEM_Rtoruloides"]["declared_crosswalk_eligible"] == "false"
    assert by_id["AlphaGEM_Rtoruloides"]["availability_status"] == "available_candidate_only"
    assert by_id["AlphaGEM_Rtoruloides"]["license"] == "MIT"


def test_unavailable_source_cannot_be_declared_crosswalk_eligible() -> None:
    row = configured_sources()[0].copy()
    row.update({
        "reference_id": "bad_metadata",
        "source_kind": "metadata_only",
        "availability_status": "candidate_only",
        "declared_crosswalk_eligible": "true",
    })
    with pytest.raises(ValueError, match="unavailable source cannot enter crosswalk"):
        validate_source_config([row])


def test_zip_member_materialization_validates_archive_and_payload(tmp_path: Path) -> None:
    source = tmp_path / "source.zip"
    payload = b"<sbml level='3' version='1'></sbml>\n"
    with zipfile.ZipFile(source, "w") as handle:
        handle.writestr("nested/model.xml", payload)

    row = {key: "" for key in REGISTRY_FIELDS}
    row.update({
        "reference_id": "fixture",
        "source_kind": "zip_member",
        "source_url": source.as_uri(),
        "archive_member": "nested/model.xml",
        "archive_sha256": sha256(source),
        "archive_bytes": str(source.stat().st_size),
        "local_path": "data/external/fixture/model.xml",
        "sha256": hashlib.sha256(payload).hexdigest(),
        "bytes": str(len(payload)),
        "availability_status": "available",
        "declared_crosswalk_eligible": "true",
    })
    row.update({
        "support_local_path": "", "support_url": "", "support_sha256": "",
        "support_bytes": "",
    })

    registry = materialize_sources(tmp_path, [row], fetch=True)

    assert (tmp_path / row["local_path"]).read_bytes() == payload
    assert registry[0]["file_status"] == "verified"
    assert registry[0]["archive_sha256"] == sha256(source)


def test_download_limit_rejects_oversized_payload(tmp_path: Path) -> None:
    source = tmp_path / "source.bin"
    source.write_bytes(b"x" * 100)
    with pytest.raises(ValueError, match="exceeds|exceeded"):
        _download(source.as_uri(), tmp_path / "target.bin", max_bytes=10)
    assert not (tmp_path / "target.bin").exists()


def test_zip_extractor_rejects_duplicate_and_oversized_members(tmp_path: Path) -> None:
    duplicate = tmp_path / "duplicate.zip"
    with pytest.warns(UserWarning, match="Duplicate name"):
        with zipfile.ZipFile(duplicate, "w") as handle:
            handle.writestr("model.xml", b"1234")
            handle.writestr("model.xml", b"1234")
    with pytest.raises(ValueError, match="duplicate member"):
        _extract_zip_member(
            duplicate, "model.xml", tmp_path / "duplicate.xml", expected_bytes=4
        )

    oversized = tmp_path / "oversized.zip"
    with zipfile.ZipFile(oversized, "w") as handle:
        handle.writestr("model.xml", b"12345")
    with pytest.raises(ValueError, match="size mismatch"):
        _extract_zip_member(
            oversized, "model.xml", tmp_path / "oversized.xml", expected_bytes=4
        )


def test_reference_balance_audit_records_invalid_formula_without_crashing() -> None:
    model = Model("formula_fixture")
    left = Metabolite(
        "left_c", formula="C32H58N2O22P2(C5H8)n", charge=0, compartment="c"
    )
    right = Metabolite("right_c", formula="C", charge=0, compartment="c")
    reaction = Reaction("R_POLYMER", lower_bound=0, upper_bound=1000)
    reaction.add_metabolites({left: -1, right: 1})
    model.add_reactions([reaction])

    mass, charge = _balance_counts(model)

    assert mass["incomplete_invalid_formula"] == 1
    assert charge["balanced"] == 1


def test_audit_accepts_valid_sbml_for_scoped_entity_crosswalk(tmp_path: Path) -> None:
    model = Model("audit_fixture")
    left = Metabolite("a_c", formula="C", charge=0, compartment="c")
    right = Metabolite("b_c", formula="C", charge=0, compartment="c")
    reaction = Reaction("TAG_SYNTHASE", name="triacylglycerol synthesis")
    reaction.bounds = (0, 1000)
    reaction.add_metabolites({left: -1, right: 1})
    reaction.gene_reaction_rule = "G1"
    model.add_reactions([reaction])
    model.objective = reaction
    path = tmp_path / "model.xml"
    write_sbml_model(model, str(path))
    row = {
        "reference_id": "fixture",
        "availability_status": "available",
        "expected_disposition": "entity_screen",
        "local_path": "model.xml",
        "file_sha256": sha256(path),
        "file_bytes": str(path.stat().st_size),
        "license_use_status": "allowed_with_attribution",
        "license": "CC-BY-4.0",
        "forbidden_transfer": "whole_model_transfer",
        "declared_crosswalk_eligible": "true",
        "notes": "",
    }
    audit = audit_reference(
        tmp_path,
        row,
        load_module_patterns(ROOT / "config/hx308_v02_reference_module_patterns.tsv"),
    )

    assert audit["file_identity_status"] == "PASS"
    assert audit["cobra_import_status"] == "PASS"
    assert audit["reaction_count"] == "1"
    assert audit["mass_balanced_reactions"] == "1"
    assert "TAG_GLYCEROLIPID" in audit["target_modules_present"]
    assert audit["crosswalk_eligible"] == "true"
    assert audit["actual_disposition"] == "entity_screen"
    assert audit["entity_filter_required"] == "false"
    assert audit["qa_status"] == "PASS_TO_ENTITY_SCREEN_CLEAN"


def test_phototrophic_pattern_does_not_reject_generic_heme_subsystem() -> None:
    model = Model("subsystem_fixture")
    left = Metabolite("heme_precursor_c", formula="C", charge=0, compartment="c")
    right = Metabolite("heme_c", formula="C", charge=0, compartment="c")
    reaction = Reaction("HEME_SYNTHASE", name="heme synthase")
    reaction.subsystem = "Porphyrin and chlorophyll metabolism"
    reaction.add_metabolites({left: -1, right: 1})
    model.add_reactions([reaction])
    patterns = load_module_patterns(
        ROOT / "config/hx308_v02_reference_module_patterns.tsv"
    )

    phototrophic = next(
        pattern for pattern in patterns
        if pattern["module_id"] == "PHOTOTROPHIC_EXCLUSION"
    )
    text = "\n".join(
        {
            "reaction_id": reaction.id,
            "name": reaction.name,
            "subsystem": reaction.subsystem,
        }[field]
        for field in phototrophic["fields"]
    )

    assert phototrophic["compiled"].search(text) is None


def test_phototrophic_exclusion_unions_text_and_frozen_compartment() -> None:
    model = Model("photo_fixture")
    cytosol = Metabolite("a_c", formula="C", charge=0, compartment="c")
    chloroplast = Metabolite("a_h", formula="C", charge=0, compartment="h")
    text_only = Reaction("PHOTON_RXN", name="photon use")
    text_only.add_metabolites({cytosol: -1})
    compartment_only = Reaction("PLASTID_RXN", name="ordinary lipid reaction")
    compartment_only.add_metabolites({chloroplast: -1})
    both = Reaction("PSII_h", name="photosystem II")
    both.add_metabolites({chloroplast: -1})
    model.add_reactions([text_only, compartment_only, both])
    model.compartments = {"c": "cytosol", "h": "chloroplast"}
    policy = {
        "compartment_ids": ("h",),
        "expected_names": ("chloroplast",),
        "expected_count": 3,
    }

    rows, pattern_count, compartment_count = _phototrophic_exclusions(
        model,
        load_module_patterns(ROOT / "config/hx308_v02_reference_module_patterns.tsv"),
        "fixture",
        policy,
    )

    assert pattern_count == 2
    assert compartment_count == 2
    assert {row["entity_id"] for row in rows} == {
        "PHOTON_RXN", "PLASTID_RXN", "PSII_h"
    }
    assert {row["exclusion_type"] for row in rows} == {
        "phototrophic_pattern",
        "forbidden_compartment",
        "pattern_and_forbidden_compartment",
    }


def test_output_directory_outside_reports_tree_is_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="must be inside"):
        build_reference_library(ROOT, tmp_path / "outside", fetch=False)

    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/freeze_hx308_v02_references.py"),
            "--offline",
            "--output",
            str(tmp_path / "outside-cli"),
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 2
    assert result.stderr.startswith("ERROR: Reference output must be inside")
    assert "Traceback" not in result.stderr


def test_bundle_gate_fails_when_actual_disposition_differs_from_policy() -> None:
    evaluation = evaluate_bundle_qa([
        {
            "reference_id": "fixture",
            "expected_disposition": "entity_screen",
            "actual_disposition": "format_blocked",
        }
    ])
    assert evaluation["status"] == "FAIL_QA_POLICY_MISMATCH"
    assert evaluation["mismatches"] == [
        {"reference_id": "fixture", "expected": "entity_screen", "actual": "format_blocked"}
    ]


def test_tool_diagnostics_are_collapsed_to_one_tsv_line() -> None:
    assert single_line("first\nsecond\r\nthird") == "first second third"


def test_tracked_reference_bundle_passes_frozen_policy_and_counts() -> None:
    report = ROOT / "reports/hx308-v02-reference-models"
    manifest = json.loads(
        (report / "reference_model_manifest.json").read_text(encoding="utf-8")
    )
    qc = read_tsv(report / "reference_model_qc.tsv")
    by_id = {row["reference_id"]: row for row in qc}

    assert manifest["qa_status"] == "PASS_WITH_DECLARED_LIMITATIONS"
    assert manifest["qa_evaluation"]["mismatches"] == []
    assert manifest["counts"] == {
        "declared_model_level_blocks": 1,
        "entity_filter_required_models": 14,
        "entity_screening_eligible_models": 13,
        "materialized_models": 15,
        "metadata_without_model": 0,
        "phototrophic_scope_filtered_models": 3,
        "phototrophic_excluded_reactions": 2634,
        "policy_candidate_only_models": 1,
        "qa_policy_mismatches": 0,
        "registered_sources": 15,
    }
    assert by_id["iRhto1120C"]["file_format"] == "cobra_json"
    assert by_id["iRhto1120N"]["actual_disposition"] == "entity_screen"
    assert by_id["AlphaGEM_Rtoruloides"]["actual_disposition"] == "candidate_only"
    assert by_id["iCY1170_DHA"]["actual_disposition"] == "format_blocked"
    assert by_id["Yeast9"]["phototrophic_exclusion_reactions"] == "0"
    assert (
        by_id["iNS934"]["phototrophic_pattern_reactions"],
        by_id["iNS934"]["phototrophic_compartment_reactions"],
        by_id["iNS934"]["phototrophic_exclusion_reactions"],
    ) == ("44", "960", "963")
    assert (
        by_id["iSO1949"]["phototrophic_pattern_reactions"],
        by_id["iSO1949"]["phototrophic_compartment_reactions"],
        by_id["iSO1949"]["phototrophic_exclusion_reactions"],
    ) == ("21", "978", "980")
    assert (
        by_id["iLB1027_lipid"]["phototrophic_pattern_reactions"],
        by_id["iLB1027_lipid"]["phototrophic_compartment_reactions"],
        by_id["iLB1027_lipid"]["phototrophic_exclusion_reactions"],
    ) == ("17", "689", "691")

    policies = load_compartment_exclusion_policy(
        ROOT / "config/hx308_v02_reference_compartment_exclusions.tsv",
        configured_sources(),
    )
    assert set(policies) == {"iNS934", "iSO1949", "iLB1027_lipid"}
    exclusions = read_tsv(report / "reference_entity_exclusions.tsv")
    assert len(exclusions) == 2634
    assert len({(row["reference_id"], row["entity_id"]) for row in exclusions}) == 2634
    assert {row["reference_id"] for row in exclusions} == set(policies)
