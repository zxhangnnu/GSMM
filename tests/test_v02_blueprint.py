from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_blueprint import (  # noqa: E402
    _scope_document,
    _scope_identity_state,
    read_tsv,
    validate_blueprint,
    validate_species_scope,
)


OUT = ROOT / "reports/hx308-v02-blueprint-crosswalk"


def test_lipid_scope_distinguishes_dpa_and_never_claims_measurement() -> None:
    rows = read_tsv(ROOT / "config/hx308_v02_lipid_species.tsv")
    validate_species_scope(rows)
    by_id = {row["species_id"]: row for row in rows}
    assert by_id["fa_22_5_n3_c"]["double_bond_positions"] == "7;10;13;16;19"
    assert by_id["fa_22_5_n6_c"]["double_bond_positions"] == "4;7;10;13;16"
    assert by_id["fa_22_5_n3_c"]["required_for_v02_task"] == "false"
    assert by_id["fa_22_5_n6_c"]["required_for_v02_task"] == "true"
    assert by_id["fa_22_5_n6_c"]["v01_candidate_id"] == "c225(6)[c]"
    assert by_id["fa_22_5_n3_c"]["v01_candidate_id"] == ""
    assert by_id["generic_tag_c"]["required_for_v02_task"] == "false"
    document = _scope_document(rows)
    assert document["scope_policy"]["measured_hx308_lipidomics_available"] is False
    assert all("measured" not in row["evidence_resolution"] for row in rows)


def test_legacy_scope_links_do_not_assert_oleate_or_generic_pool_identity() -> None:
    rows = read_tsv(ROOT / "config/hx308_v02_lipid_species.tsv")
    by_candidate: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        if row["v01_candidate_id"]:
            by_candidate.setdefault(row["v01_candidate_id"], []).append(row)
    assert _scope_identity_state(by_candidate["c181[c]"])[:2] == (
        "stereo_positional_ambiguous", "positional_isomer"
    )
    assert _scope_identity_state(by_candidate["pa[c]"])[:2] == (
        "generic_pool", "generic_pool"
    )
    assert _scope_identity_state(by_candidate["tagly[c]"])[:2] == (
        "generic_pool", "generic_pool_and_explicit_task_species_not_equivalent"
    )


def test_blueprint_covers_required_lipid_and_terpenoid_modules() -> None:
    rows = read_tsv(ROOT / "config/hx308_v02_pathway_blueprint.tsv")
    validate_blueprint(rows)
    assert sum(row["domain"] == "lipid" for row in rows) >= 28
    assert sum(row["domain"] == "terpenoid" for row in rows) >= 9
    assert all(row["search_terms"] for row in rows)
    modules = {row["module"] for row in rows}
    assert {"coa_supply", "atp_supply", "resource_competition"} <= modules


def test_blueprint_uses_frozen_bindings_without_keyword_false_positives() -> None:
    lipid = {row["blueprint_id"]: row for row in read_tsv(OUT / "lipid_pathway_blueprint.tsv")}
    terpenoid = {row["blueprint_id"]: row for row in read_tsv(OUT / "terpenoid_pathway_blueprint.tsv")}
    assert lipid["LIP001"]["candidate_reaction_ids"] == "AUR0026"
    assert lipid["LIP002"]["candidate_reaction_ids"] == "AUR0016;AUR0017"
    assert lipid["LIP008"]["candidate_reaction_ids"] == "AUR1176"
    assert lipid["LIP032"]["completion_status"] == "network_gap"
    assert "AUR1179" not in lipid["LIP008"]["candidate_reaction_ids"]
    assert lipid["LIP023"]["candidate_reaction_ids"] == "AUR0723"
    assert "TRNAH" not in lipid["LIP023"]["candidate_reaction_ids"]
    assert lipid["LIP026"]["completion_status"] == "network_gap"
    assert lipid["LIP010"]["completion_status"] == "network_gap"
    assert lipid["LIP011"]["candidate_reaction_ids"] == "AUR1697"
    assert "AUR1701" in lipid["LIP027"]["candidate_reaction_ids"].split(";")
    assert "AUR1701" in lipid["LIP028"]["candidate_reaction_ids"].split(";")
    assert terpenoid["TER002"]["candidate_reaction_ids"] == "AUR0560"
    assert terpenoid["TER004"]["candidate_reaction_ids"] == "AUR0564"
    assert all(
        row["review_status"] == "candidate_set_frozen_requires_v02_hard_gate_adjudication"
        for row in [*lipid.values(), *terpenoid.values()]
    )


def test_built_crosswalk_has_unique_keys_and_no_name_only_high_confidence() -> None:
    metabolite_rows = read_tsv(OUT / "metabolite_crosswalk.tsv")
    reaction_rows = read_tsv(OUT / "reaction_crosswalk.tsv")
    metabolite_keys = [(row["reference_id"], row["reference_metabolite_id"]) for row in metabolite_rows]
    reaction_keys = [(row["reference_id"], row["reference_reaction_id"]) for row in reaction_rows]
    assert len(metabolite_keys) == len(set(metabolite_keys))
    assert len(reaction_keys) == len(set(reaction_keys))
    assert not any(
        row["mapping_method"] == "formula_charge_compartment_name"
        and row["mapping_confidence"] == "high"
        for row in metabolite_rows
    )
    assert all(
        row["direction_status"] != "consistent"
        or row["mapping_status"] == "exact_stoichiometry"
        for row in reaction_rows
    )
    assert all(
        row["participant_mapping_status"] == "complete_compartment_resolved"
        for row in reaction_rows if row["mapping_status"] == "exact_stoichiometry"
    )
    scoped_conflicts = {
        row["conflict_type"]
        for row in read_tsv(OUT / "mapping_conflicts.tsv")
    }
    assert "stereo_or_positional_identity_ambiguous" in scoped_conflicts
    assert "generic_pool_not_exact_identity" in scoped_conflicts
    assert not any(
        row["hx308_metabolite_id"] == "c181[c]"
        and row["mapping_status"] == "exact"
        for row in metabolite_rows
    )
    assert not any(
        row["hx308_metabolite_id"] in {"pa[c]", "dagly[c]", "tagly[c]"}
        and row["identity_conflict"] == "none"
        for row in metabolite_rows
    )
    assert all(
        row["mapping_status"] == "generic_pool"
        for row in metabolite_rows
        if row["hx308_metabolite_id"] in {"pa[c]", "dagly[c]", "tagly[c]"}
    )


def test_reference_entities_reconcile_and_exclusions_do_not_enter_crosswalk() -> None:
    manifest = json.loads((OUT / "blueprint_crosswalk_manifest.json").read_text())
    excluded = {
        (row["reference_id"], row["entity_type"], row["entity_id"])
        for row in read_tsv(ROOT / "reports/hx308-v02-reference-models/reference_entity_exclusions.tsv")
    }
    metabolite_rows = read_tsv(OUT / "metabolite_crosswalk.tsv")
    reaction_rows = read_tsv(OUT / "reaction_crosswalk.tsv")
    assert not any((row["reference_id"], "metabolite", row["reference_metabolite_id"]) in excluded for row in metabolite_rows)
    assert not any((row["reference_id"], "reaction", row["reference_reaction_id"]) in excluded for row in reaction_rows)
    for counts in manifest["reference_reconciliation"]["reconciliation"].values():
        assert counts["metabolites_total"] == counts["metabolites_accounted"]
        assert counts["metabolites_total"] == counts["metabolite_status_accounted"]
        assert counts["reactions_total"] == counts["reactions_accounted"]
    statuses = manifest["counts"]["metabolite_mapping_status_counts"]
    assert statuses["exact"] > 0
    assert statuses["stereo_positional_ambiguous"] > 0
    assert statuses["generic_pool"] > 0
    assert statuses["compartment_unresolved"] > 0
    assert statuses["conflict"] > 0


def test_scope_yaml_is_json_compatible_yaml_and_manifest_passes() -> None:
    scope = json.loads((OUT / "lipid_species_scope.yaml").read_text())
    manifest = json.loads((OUT / "blueprint_crosswalk_manifest.json").read_text())
    assert scope["scope_policy"]["dpa_policy"] == "n3_and_n6_are_distinct"
    assert manifest["qa_status"] == "PASS"
    assert manifest["claims"]["name_only_high_confidence_mapping_allowed"] is False


def test_schema_drives_headers_keys_enums_counts_links_and_artifact_hashes() -> None:
    schema = json.loads((OUT / "blueprint_crosswalk_schema.json").read_text())
    manifest = json.loads((OUT / "blueprint_crosswalk_manifest.json").read_text())
    scope = json.loads((OUT / "lipid_species_scope.yaml").read_text())
    table_rows: dict[str, list[dict[str, str]]] = {}
    for filename, specification in schema["tables"].items():
        if filename == "lipid_species_scope.yaml":
            rows = scope["species"]
            assert set(rows[0]) == set(specification["fields"])
        else:
            path = OUT / filename
            with path.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows = list(reader)
                assert reader.fieldnames == specification["fields"]
        assert len(rows) == specification["row_count"]
        key_fields = specification["primary_key"]
        keys = [tuple(row[field] for field in key_fields) for row in rows]
        assert all(all(value for value in key) for key in keys)
        assert len(keys) == len(set(keys))
        table_rows[filename] = rows

    assert set(schema["tables"]) == {
        "lipid_species_scope.yaml", "lipid_pathway_blueprint.tsv",
        "terpenoid_pathway_blueprint.tsv", "pathway_completion_matrix.tsv",
        "metabolite_crosswalk.tsv", "reaction_crosswalk.tsv",
        "unmapped_reference_entities.tsv", "mapping_conflicts.tsv",
    }
    for qualified_field, allowed in schema["enums"].items():
        filename, field = qualified_field.rsplit(".", 1)
        observed = {row[field] for row in table_rows[filename]}
        assert observed <= set(allowed), (qualified_field, observed - set(allowed))

    for filename, specification in schema["tables"].items():
        for field in specification["fields"]:
            if (
                field.endswith("status")
                or field.endswith("gate")
                or field in {"identity_conflict", "remaining_gate"}
            ):
                assert f"{filename}.{field}" in schema["enums"]

    for relation in schema["foreign_keys"]:
        source_table, source_field = relation["from"].rsplit(".", 1)
        target_path, target_field = relation["to"].rsplit(".", 1)
        target_values = {
            row[target_field] for row in read_tsv(ROOT / target_path)
        }
        assert {
            row[source_field] for row in table_rows[source_table]
        } <= target_values

    actual_artifacts = {
        path.name for path in OUT.iterdir()
        if path.name != "blueprint_crosswalk_manifest.json"
    }
    assert set(manifest["artifacts"]) == actual_artifacts
    for filename, record in manifest["artifacts"].items():
        path = OUT / filename
        assert path.stat().st_size == record["bytes"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]
        assert record["bytes"] <= 10 * 1024 * 1024
