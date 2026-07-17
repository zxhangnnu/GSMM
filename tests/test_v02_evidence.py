from __future__ import annotations

import csv
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_evidence import (  # noqa: E402
    GENE_GROUPS,
    REACTION_GROUPS,
    load_label_rules,
    load_weights,
    read_tsv,
)


OUT = ROOT / "reports/hx308-v02-evidence"


def test_scoring_weights_and_source_states_are_frozen() -> None:
    policy = ROOT / "config/hx308_v02_evidence_scoring_policy.tsv"
    rules_path = ROOT / "config/hx308_v02_evidence_label_scores.tsv"
    assert sum(load_weights(policy, "gene").values()) == 1.0
    assert sum(load_weights(policy, "reaction").values()) == 1.0
    rules = load_label_rules(rules_path)
    assert set(rules) == {
        *(("gene", group) for group in GENE_GROUPS),
        *(("reaction", group) for group in REACTION_GROUPS),
    }
    observations = Counter()
    for group_rules in rules.values():
        for row in group_rules:
            observations[row["observation_status"]] += 1
            if row["availability"] == "0":
                assert row["score"] == ""
                if row["observation_status"] == "no_hit":
                    assert row["source_run_status"] == "completed"
                else:
                    assert row["source_run_status"] == "not_run_out_of_scope"
                    assert row["observation_status"] == "not_applicable"
            else:
                assert row["source_run_status"] == "completed"
                assert row["score"] in {"0.00", "0.25", "0.50", "0.75", "1.00"}
            if row["observation_status"] == "no_hit":
                assert row["availability"] == "0"
                assert row["score"] == ""
    assert observations["no_hit"] >= 5
    assert observations["not_applicable"] >= 5


def test_gene_scores_are_reaction_specific_auditable_and_arithmetically_exact() -> None:
    rows = read_tsv(OUT / "gene_reaction_evidence_matrix.tsv")
    weights = load_weights(ROOT / "config/hx308_v02_evidence_scoring_policy.tsv", "gene")
    assert len(rows) == 11187
    assert len({(row["reaction_id"], row["gene_id"]) for row in rows}) == len(rows)
    for row in rows:
        coverage = effective = 0.0
        assert row["atomic_evidence_ids"]
        assert "accepted=true" not in " ".join(
            row[f"{group}_evidence_label"] for group in GENE_GROUPS
        )
        for group in GENE_GROUPS:
            suffix = group[2:].lower()
            available = row[f"A_{suffix}"] == "1"
            if available:
                assert row[f"{group}_source_run_status"] == "completed"
                assert row[group] in {"0.00", "0.25", "0.50", "0.75", "1.00"}
                coverage += weights[group]
                effective += weights[group] * float(row[group])
                if row[f"{group}_observation_status"] == "no_hit":
                    assert row[group] == "0.00"
            else:
                assert row[group] == ""
                if row[f"{group}_observation_status"] == "no_hit":
                    assert row[f"{group}_source_run_status"] == "completed"
                else:
                    assert row[f"{group}_source_run_status"] == "not_run_out_of_scope"
                    assert row[f"{group}_observation_status"] == "not_applicable"
        assert abs(float(row["C_gene"]) - coverage) < 1e-6
        assert abs(float(row["S_effective"]) - effective) < 1e-6
        assert abs(
            float(row["S_gene_final"])
            - max(0.0, effective - float(row["P_conflict"]))
        ) < 1e-6
        assert row["E_structure_source_run_status"] == "not_run_out_of_scope"
        assert row["E_structure_observation_status"] == "not_applicable"


def test_ambiguous_template_clusters_are_never_assigned_to_one_reaction() -> None:
    unresolved = read_tsv(OUT / "unresolved_cluster_gene_evidence.tsv")
    atomic = read_tsv(OUT / "atomic_evidence_ledger.tsv")
    details = {
        row["atomic_evidence_id"]: row
        for name in (
            "atomic_evidence_source_records.tsv",
            "atomic_evidence_adjudications.tsv",
        )
        for row in read_tsv(OUT / name)
    }
    atom_by_id = {row["atomic_evidence_id"]: row for row in atomic}
    assert len(unresolved) == 3715
    assert len({row["source_record_locator"] for row in unresolved}) == len(unresolved)
    assert any(len(row["candidate_reaction_ids"].split(";")) > 1 for row in unresolved)
    for row in unresolved:
        atom = atom_by_id[row["atomic_evidence_id"]]
        assert atom["source_id"] == "SRC002"
        assert atom["entity_type"] == "cluster_gene"
        assert atom["reaction_id"] == ""
        assert details[row["atomic_evidence_id"]]["source_record_locator"] == row["source_record_locator"].rsplit("#", 1)[-1]
        assert row["mapping_status"] == "cluster_level_not_scored"
    cluster_atoms = [row for row in atomic if row["entity_type"] == "cluster_gene"]
    assert len(cluster_atoms) == len(unresolved)


def test_reaction_scores_use_only_independent_reference_consensus() -> None:
    rows = read_tsv(OUT / "reaction_existence_evidence.tsv")
    weights = load_weights(ROOT / "config/hx308_v02_evidence_scoring_policy.tsv", "reaction")
    assert len(rows) == 4046
    for row in rows:
        if row["modeling_construct"] == "true":
            assert row["reaction_score_status"] == "not_applicable_modeling_construct"
            assert row["S_reaction_final"] == ""
            assert all(row[group] == "" for group in REACTION_GROUPS)
            continue
        assert row["hard_gate_status"] in {"pending", "fail"}
        assert "compartment_gate_not_evaluated" in row["hard_gate_reasons"]
        assert "transport_gate_not_evaluated" in row["hard_gate_reasons"]
        assert "network_safety_gate_not_evaluated" in row["hard_gate_reasons"]
        if row["P_reaction_conflict"] != "0.000000":
            assert "direction_conflict_pending_resolution" in row["hard_gate_reasons"]
        for group in (
            "R_species", "R_phylogeny", "R_pathway_context", "R_mechanism"
        ):
            assert row[f"A_{group[2:].lower()}"] == "0"
            assert row[f"{group}_source_run_status"] == "not_run_out_of_scope"
            assert row[f"{group}_observation_status"] == "not_applicable"
            assert row[group] == ""
        assert row["R_reference_consensus_source_run_status"] == "completed"
        assert not re.search(
            r"mass|charge|blueprint|active", row["R_reference_consensus_evidence_label"]
        )
        if row["R_reference_consensus_observation_status"] == "no_hit":
            assert row["A_reference_consensus"] == "0"
            assert row["R_reference_consensus"] == ""
            assert row["C_reaction"] == "0.000000"
            assert row["S_reaction_observed"] == ""
            assert row["S_reaction_effective"] == "0.000000"
        else:
            assert row["A_reference_consensus"] == "1"
            expected = weights["R_reference_consensus"] * float(
                row["R_reference_consensus"]
            )
            assert abs(float(row["C_reaction"]) - weights["R_reference_consensus"]) < 1e-6
            assert abs(float(row["S_reaction_effective"]) - expected) < 1e-6


def test_modeling_gates_close_failures_and_bind_documented_exchanges() -> None:
    gates = read_tsv(OUT / "modeling_construct_gate.tsv")
    statuses = {
        row["reaction_id"]: row
        for row in read_tsv(OUT / "reaction_status_registry.tsv")
    }
    reactions = {
        row["reaction_id"]: row
        for row in read_tsv(OUT / "reaction_existence_evidence.tsv")
    }
    assert len(gates) == 512
    assert {row["reaction_id"] for row in gates} == {
        row["reaction_id"]
        for row in reactions.values()
        if row["modeling_construct"] == "true"
    }
    assert any(row["gate_status"] == "fail_undocumented_exchange" for row in gates)
    assert any(row["gate_status"] == "fail_unscoped_biomass" for row in gates)
    assert next(
        row for row in gates if row["reaction_id"] == "BIOMASS_cofactor_c"
    )["gate_status"] == "fail_unscoped_biomass"
    assert any(row["gate_status"] == "pass_condition_controlled" for row in gates)
    for gate in gates:
        status = statuses[gate["reaction_id"]]
        if gate["gate_status"].startswith("fail"):
            assert gate["simulation_action"] == "close_or_exclude"
            assert status["simulation_status"] == "inactive_retained"
            assert status["bounds_after_provisional"] == "0,0"
        else:
            assert gate["condition_or_task"]
        if gate["gate_status"] == "pass_condition_controlled":
            assert gate["source"] == "config/hx308_stage1_media_exchange_mapping.tsv"
            assert gate["condition_or_task"]
            assert "=" in gate["allowed_bounds"]
        if gate["gate_status"] == "fail_undocumented_exchange":
            assert gate["source"] == "reports/hx308-v02-baseline/v01_reaction_baseline.tsv"


def test_gene_score_not_applicable_is_limited_to_modeling_or_nonenzymatic_roles() -> None:
    baseline = {
        row["reaction_id"]: row
        for row in read_tsv(ROOT / "reports/hx308-v02-baseline/v01_reaction_baseline.tsv")
    }
    statuses = read_tsv(OUT / "reaction_status_registry.tsv")
    pattern = re.compile(r"spontaneous|non.?enzym|passive diffusion|free diffusion", re.I)
    biological_not_applicable = []
    for status in statuses:
        base = baseline[status["reaction_id"]]
        if base["modeling_construct"] == "true":
            assert status["gene_score_status"] == "not_applicable"
            assert status["gpr_gate_status"] == "not_applicable"
        elif status["gene_score_status"] == "not_applicable":
            biological_not_applicable.append(status)
            assert pattern.search(base["name"])
            assert status["gpr_gate_status"] == "not_applicable"
            assert status["legacy_gpr_audit_status"] == (
                "present_requires_removal_review" if base["gpr"] else "none_expected"
            )
    assert biological_not_applicable
    by_id = {row["reaction_id"]: row for row in biological_not_applicable}
    for reaction_id in (
        "AUR1055", "AUR1056", "AUR1057", "AUR1069",
        "AUR1205", "AUR1206", "AUR1762",
    ):
        assert by_id[reaction_id]["legacy_gpr_audit_status"] == "present_requires_removal_review"


def test_calibration_has_no_label_leakage_and_gprs_are_not_invented() -> None:
    calibration = read_tsv(OUT / "evidence_score_calibration.tsv")
    assert calibration == [{
        "calibration_id": "CAL001",
        "threshold_policy": "gene_B_or_A+C>=0.65+two_groups+hard_gate_pass",
        "label_set": "not_available_independent_of_feature_generation",
        "positive_examples": "0",
        "negative_examples": "0",
        "holdout_examples": "0",
        "sensitivity": "",
        "specificity": "",
        "calibration_status": "not_performed_no_independent_labels",
        "rationale": calibration[0]["rationale"],
    }]
    assert "excluded" in calibration[0]["rationale"]
    baseline = {
        row["reaction_id"]: row
        for row in read_tsv(ROOT / "reports/hx308-v02-baseline/v01_reaction_baseline.tsv")
    }
    for proposal in read_tsv(OUT / "gpr_proposals.tsv"):
        current = baseline[proposal["reaction_id"]]["gpr"]
        assert proposal["current_gpr"] == current
        if current:
            assert proposal["proposed_gpr"] == current
            assert proposal["proposal_status"] == "carry_forward_current_unchanged"
        else:
            assert proposal["proposed_gpr"] == ""
            assert proposal["logic_type"] == "candidate_inventory_no_boolean_proposal"


def test_atomic_evidence_has_raw_locators_metrics_licenses_and_resolved_links() -> None:
    index = read_tsv(OUT / "atomic_evidence_ledger.tsv")
    source_details = read_tsv(OUT / "atomic_evidence_source_records.tsv")
    adjudication_details = read_tsv(OUT / "atomic_evidence_adjudications.tsv")
    detail_by_id = {
        row["atomic_evidence_id"]: row
        for row in [*source_details, *adjudication_details]
    }
    atomic = [
        {**row, **detail_by_id[row["atomic_evidence_id"]]}
        for row in index
    ]
    sources = read_tsv(OUT / "evidence_source_registry.tsv")
    genes = read_tsv(OUT / "gene_reaction_evidence_matrix.tsv")
    reactions = read_tsv(OUT / "reaction_existence_evidence.tsv")
    manifest = json.loads((OUT / "evidence_manifest.json").read_text())
    assert len(atomic) == manifest["counts"]["atomic_evidence_rows"] == 96312
    assert len({row["atomic_evidence_id"] for row in atomic}) == len(atomic)
    assert len(detail_by_id) == len(atomic)
    assert {
        row["atomic_evidence_id"] for row in source_details
    }.isdisjoint({row["atomic_evidence_id"] for row in adjudication_details})
    index_by_id = {row["atomic_evidence_id"]: row for row in index}
    assert all(index_by_id[row["atomic_evidence_id"]]["detail_class"] == "source_record" for row in source_details)
    assert all(index_by_id[row["atomic_evidence_id"]]["detail_class"] == "adjudication" for row in adjudication_details)
    source_by_id = {row["source_id"]: row for row in sources}
    assert len(source_by_id) == len(sources) == 13
    assert source_by_id["SRC006"]["source_version"] == (
        "DeepLoc-2.1+TargetP-2.0+SignalP-6.0i-Fast+WoLF-PSORT-0.2+TMbed-1.0.2"
    )
    line_counts: dict[str, int] = {}
    for source in sources:
        path = ROOT / source["source_path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == source["source_sha256"]
        assert source["source_version"] and source["access_date"]
        assert source["license_or_access"] and source["license_evidence"]
        line_counts[source["source_id"]] = sum(1 for _ in path.open(encoding="utf-8"))
    atom_ids = {row["atomic_evidence_id"] for row in atomic}
    for atom in atomic:
        source = source_by_id[atom["source_id"]]
        assert atom["group_id"] in source["group_ids"].split(";")
        assert atom["source_record_locator"]
        if atom["source_record_locator"].startswith("row="):
            row_number = int(atom["source_record_locator"].split("=", 1)[1])
            assert 2 <= row_number <= line_counts[atom["source_id"]]
        else:
            assert atom["entity_type"] in {
                "source_query_audit", "reaction_specific_adjudication"
            }
            assert atom["source_record_locator"].startswith("query=")
        if atom["availability"] == "0":
            if atom["observation_status"] == "no_hit":
                assert source["source_run_status"] == "completed"
            else:
                assert source["source_run_status"] == "not_run_out_of_scope"
                assert atom["observation_status"] == "not_applicable"
        if atom["observation_status"] == "no_hit":
            assert atom["availability"] == "0"
            assert source["source_run_status"] == "completed"
        for parent in filter(None, atom["parent_atomic_evidence_ids"].split(";")):
            assert parent in atom_ids
        if atom["entity_type"] == "reaction_specific_adjudication":
            assert atom["reaction_id"] and atom["gene_id"]
            assert atom["expected_target"] and atom["comparison_rule"]
    candidate_atoms = [row for row in atomic if row["source_id"] == "SRC002"]
    assert any(
        row["identity"] and row["query_coverage"] and row["target_coverage"]
        and row["bitscore"]
        for row in candidate_atoms
    )
    swiss_atoms = [row for row in atomic if row["source_id"] == "SRC004"]
    assert all(
        row["identity"] and row["query_coverage"] and row["target_coverage"]
        and row["e_value"] and row["bitscore"]
        for row in swiss_atoms
    )
    atom_by_id = {row["atomic_evidence_id"]: row for row in atomic}
    for aggregate in [*genes, *reactions]:
        linked = set(filter(None, aggregate["atomic_evidence_ids"].split(";")))
        penalties = set(filter(None, aggregate["penalty_evidence_ids"].split(";")))
        assert linked <= atom_ids
        assert penalties <= linked
        assert all(
            atom_by_id[atom_id]["observation_status"] == "conflict"
            for atom_id in penalties
        )

    for aggregate in genes:
        penalties = [
            atom_by_id[atom_id]
            for atom_id in aggregate["penalty_evidence_ids"].split(";")
            if atom_id
        ]
        if float(aggregate["P_conflict"]) > 0:
            assert penalties
        assert all(
            atom["reaction_id"] == aggregate["reaction_id"]
            and atom["gene_id"] == aggregate["gene_id"]
            and atom["group_id"] in {
                "gene_model_conflict", "paralog_conflict", "E_context"
            }
            for atom in penalties
        )

    for aggregate in reactions:
        penalties = [
            atom_by_id[atom_id]
            for atom_id in aggregate["penalty_evidence_ids"].split(";")
            if atom_id
        ]
        if aggregate["P_reaction_conflict"] and float(aggregate["P_reaction_conflict"]) > 0:
            assert penalties
        assert all(
            atom["reaction_id"] == aggregate["reaction_id"]
            and atom["gene_id"] == ""
            and atom["group_id"] == "direction_conflict"
            for atom in penalties
        )

    for aggregate in genes:
        linked = [
            atom_by_id[atom_id]
            for atom_id in aggregate["atomic_evidence_ids"].split(";")
            if atom_id
        ]
        for group in GENE_GROUPS:
            observation = aggregate[f"{group}_observation_status"]
            assert any(
                atom["group_id"] == group
                and atom["observation_status"] == observation
                and (
                    observation == "not_applicable"
                    or atom["reaction_id"] == aggregate["reaction_id"]
                )
                for atom in linked
            )


def test_status_partition_and_missing_sources_remain_nonactivating() -> None:
    baseline_ids = {
        row["reaction_id"]
        for row in read_tsv(ROOT / "reports/hx308-v02-baseline/v01_reaction_baseline.tsv")
    }
    registry = read_tsv(OUT / "reaction_status_registry.tsv")
    assert len(registry) == len(baseline_ids) == 4046
    assert {row["reaction_id"] for row in registry} == baseline_ids
    partitions = [
        read_tsv(OUT / name)
        for name in ("accepted_reactions.tsv", "blocked_candidates.tsv", "rejected_reactions.tsv")
    ]
    partition_ids = [{row["reaction_id"] for row in rows} for rows in partitions]
    assert all(not (left & right) for index, left in enumerate(partition_ids) for right in partition_ids[index + 1:])
    assert set().union(*partition_ids) == baseline_ids
    assert {row["decision_status"] for row in registry} == {"provisional_pending_model_build"}
    assert all(
        row["simulation_status"] == "inactive_retained"
        and row["bounds_after_provisional"] == "0,0"
        for row in registry
        if row["evidence_status"] == "Candidate"
        and row["hard_gate_status"] in {"pending", "fail"}
    )
    mining = read_tsv(OUT / "gene_mining_candidates.tsv")
    structure = read_tsv(OUT / "structure_hits.tsv")
    assert mining and structure
    assert {row["adjudication_status"] for row in mining} == {
        "blocked_pending_missing_search_families"
    }
    assert {row["structure_search_status"] for row in mining} == {
        "not_run_out_of_scope"
    }
    assert {row["available_for_scoring"] for row in structure} == {"false"}
    assert {row["decision"] for row in structure} == {
        "missing_evidence_not_negative_support"
    }


def test_schema_drives_headers_keys_enums_relations_counts_and_hashes() -> None:
    schema = json.loads((OUT / "evidence_bundle_schema.json").read_text())
    manifest = json.loads((OUT / "evidence_manifest.json").read_text())
    tsv_names = {path.name for path in OUT.glob("*.tsv")}
    assert set(schema["tables"]) == tsv_names
    table_rows: dict[str, list[dict[str, str]]] = {}
    for filename, specification in schema["tables"].items():
        with (OUT / filename).open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
            assert reader.fieldnames == specification["fields"]
        assert len(rows) == specification["row_count"]
        keys = [tuple(row[field] for field in specification["primary_key"]) for row in rows]
        assert all(all(value for value in key) for key in keys)
        assert len(keys) == len(set(keys))
        table_rows[filename] = rows
    for qualified_field, allowed in schema["enums"].items():
        filename, field = qualified_field.rsplit(".", 1)
        assert {row[field] for row in table_rows[filename]} <= set(allowed)
    for filename, specification in schema["tables"].items():
        for field in specification["fields"]:
            if field.endswith("status") or field in {
                "decision", "recommendation", "modeling_role", "simulation_action",
                "available_for_scoring", "coverage_limited", "manual_decision",
            }:
                assert f"{filename}.{field}" in schema["enums"]
    for relation in schema["foreign_keys"]:
        source_table, source_field = relation["from"].rsplit(".", 1)
        target_table, target_field = relation["to"].rsplit(".", 1)
        assert {row[source_field] for row in table_rows[source_table]} <= {
            row[target_field] for row in table_rows[target_table]
        }
    for relation in schema["composite_foreign_keys"]:
        target = {
            tuple(row[field] for field in relation["to_fields"])
            for row in table_rows[relation["to_table"]]
        }
        assert {
            tuple(row[field] for field in relation["from_fields"])
            for row in table_rows[relation["from_table"]]
        } <= target
    for relation in schema["multi_value_foreign_keys"]:
        source_table, source_field = relation["from"].rsplit(".", 1)
        target_table, target_field = relation["to"].rsplit(".", 1)
        target_values = {row[target_field] for row in table_rows[target_table]}
        values = {
            value
            for row in table_rows[source_table]
            for value in row[source_field].split(relation["delimiter"])
            if value
        }
        if not relation["allow_empty"]:
            assert all(row[source_field] for row in table_rows[source_table])
        assert values <= target_values
    expected_inputs = {
        "models/hx308/stage1/v0.1/models/iHX308-GENRE-v0.1-full.json",
        "reports/hx308-v02-baseline/v01_reaction_baseline.tsv",
        "config/hx308_v02_evidence_scoring_policy.tsv",
        "config/hx308_v02_evidence_label_scores.tsv",
        "reports/hx308-gpr/comprehensive-scaffold/leaf_evidence_audit.tsv",
        "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv",
        "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
        "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv",
        "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv",
        "reports/hx308-v02-localization/localization_consensus.tsv",
        "reports/hx308-v02-localization/localization_manifest.json",
        "reports/hx308-v02-localization/localization_conflicts.tsv",
        "reports/hx308-v02-localization/localization_review_queue.tsv",
        "reports/hx308-v02-blueprint-crosswalk/reaction_crosswalk.tsv",
        "reports/hx308-v02-reference-models/reference_model_registry.tsv",
        "config/hx308_stage1_media_exchange_mapping.tsv",
        "reports/hx308-lipid-gene-model-audit/audit_classification.tsv",
        "reports/hx308-gpr/transport-complex-completion/transport_candidate_triage.tsv",
        "reports/hx308-gpr/transport-complex-completion/incomplete_complex_queue.tsv",
    }
    assert set(manifest["inputs"]) == expected_inputs
    assert manifest["localization_qa_status"] == (
        "PASS_WITH_DECLARED_SIGNALP_SLOW_MODEL_GAP"
    )
    assert manifest["claims"]["modern_localization_baselines_completed"] is True
    assert manifest["claims"]["deeploc_accurate_review_completed"] is True
    assert manifest["claims"]["targetp_long_review_completed"] is True
    assert manifest["claims"]["signalp_slow_sequential_review_completed"] is False
    for relative, digest in manifest["inputs"].items():
        assert hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == digest
    actual_artifacts = {
        path.name for path in OUT.iterdir() if path.name != "evidence_manifest.json"
    }
    assert set(manifest["artifacts"]) == actual_artifacts
    for filename, record in manifest["artifacts"].items():
        path = OUT / filename
        assert path.stat().st_size == record["bytes"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]


def test_clean_directory_rebuild_is_byte_identical(tmp_path: Path) -> None:
    target = tmp_path / "evidence"
    result = subprocess.run(
        [
            str(ROOT / ".venv/modeling/bin/python"),
            str(ROOT / "scripts/build_hx308_v02_evidence.py"),
            "--output", str(target),
        ],
        cwd=ROOT, text=True, capture_output=True, check=False,
    )
    assert result.returncode == 0, result.stderr
    assert {path.name for path in target.iterdir()} == {
        path.name for path in OUT.iterdir()
    }
    for expected in OUT.iterdir():
        observed = target / expected.name
        assert hashlib.sha256(observed.read_bytes()).hexdigest() == hashlib.sha256(
            expected.read_bytes()
        ).hexdigest()
