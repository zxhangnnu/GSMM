from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/publish_hx308_stage11_v01.py"
SPEC = importlib.util.spec_from_file_location("publish_hx308_stage11_v01", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def fixture(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    table_roles = {
        "reaction_chemistry_decisions", "mnxref_repair_candidates",
        "metabolic_tasks", "memote_scorecard", "chemistry_resource_manifest",
    }
    for role, (source, _) in MODULE.PAYLOADS.items():
        path = root / source
        path.parent.mkdir(parents=True, exist_ok=True)
        if role.endswith("_sbml"):
            path.write_text(f"<{role}/>\n", encoding="utf-8")
        elif role.endswith("_json"):
            write_json(path, {})
        elif role not in table_roles:
            path.write_text("fixture\n", encoding="utf-8")

    write_tsv(
        root / MODULE.PAYLOADS["reaction_chemistry_decisions"][0],
        [{"reaction_id": f"R{index}"} for index in range(1058)],
    )
    write_tsv(
        root / MODULE.PAYLOADS["mnxref_repair_candidates"][0],
        [{"model_reaction_id": f"R{index}"} for index in range(1058)],
    )
    for role in ("metabolic_tasks", "memote_scorecard", "chemistry_resource_manifest"):
        write_tsv(root / MODULE.PAYLOADS[role][0], [{"field": "value"}])

    full = root / MODULE.PAYLOADS["full_genre_sbml"][0]
    simulation = root / MODULE.PAYLOADS["simulation_ready_sbml"][0]
    write_json(root / MODULE.PAYLOADS["chemistry_repair_summary"][0], {
        "input_disabled_reactions": 1058,
        "chemistry_repaired": 5,
        "chemistry_resolved_redundant": 1,
        "validated_and_reactivated": 0,
        "full_genre_reactions": 4046,
        "simulation_ready_reactions": 2988,
        "decision_counts": {"unresolved_retained_disabled": 1052},
    })
    write_json(root / MODULE.PAYLOADS["mnxref_repair_summary"][0], {
        "counts": {"output_rows": 1058, "exact_undirected_equation_matches": 25},
        "policy": {"direction_supported": False},
    })
    write_json(root / MODULE.PAYLOADS["full_genre_sbml_roundtrip"][0], {
        "status": "PASS", "model_sha256": digest(full),
        "counts": {"reactions": 4046, "metabolites": 3646, "genes": 1650},
    })
    write_json(root / MODULE.PAYLOADS["simulation_ready_sbml_roundtrip"][0], {
        "status": "PASS", "model_sha256": digest(simulation),
        "counts": {"reactions": 2988, "metabolites": 2553, "genes": 1650},
    })
    write_json(root / MODULE.PAYLOADS["metabolic_tasks_summary"][0], {
        "status_counts": {"PASS": 10, "FAIL": 0, "NOT_CONFIGURED": 7, "ERROR": 0},
        "required_task_gate": "INCOMPLETE",
    })
    write_json(root / MODULE.PAYLOADS["memote_run_metadata"][0], {
        "model_sha256": digest(simulation),
        "memote_total_score": 0.8958743038684406,
        "versions": {"memote": "0.17.0"},
    })
    return root


def test_publish_bundle_copies_two_model_roles_and_all_audit_tables(tmp_path: Path) -> None:
    root = fixture(tmp_path)
    output = tmp_path / "bundle"
    manifest = MODULE.publish_bundle(root, output, export_parameters=False)

    assert manifest["model_roles"]["full_genre"]["counts"]["reactions"] == 4046
    assert manifest["model_roles"]["simulation_ready_gem"]["counts"]["reactions"] == 2988
    assert manifest["chemistry_repair"]["input_disabled_reactions"] == 1058
    assert manifest["qa"]["mnxref_exact_undirected_matches"] == 25
    assert len(manifest["artifacts"]) == len(MODULE.PAYLOADS)
    for artifact in manifest["artifacts"].values():
        copied = output / artifact["path"]
        assert copied.is_file()
        assert digest(copied) == artifact["sha256"]


def test_publish_bundle_rejects_a_missing_decision_row(tmp_path: Path) -> None:
    root = fixture(tmp_path)
    write_tsv(
        root / MODULE.PAYLOADS["reaction_chemistry_decisions"][0],
        [{"reaction_id": f"R{index}"} for index in range(1057)],
    )
    try:
        MODULE.publish_bundle(root, tmp_path / "bundle", export_parameters=False)
    except ValueError as error:
        assert "1,058 rows" in str(error)
    else:
        raise AssertionError("A truncated decision ledger must be rejected")


def test_export_model_tables_includes_complete_bounds_gpr_and_stoichiometry(
    tmp_path: Path,
) -> None:
    from cobra import Metabolite, Model, Reaction
    from cobra.io import write_sbml_model

    model = Model("fixture")
    a = Metabolite("a_c", formula="C", charge=0, compartment="c")
    b = Metabolite("b_c", formula="C", charge=0, compartment="c")
    reaction = Reaction("R1", lower_bound=-10, upper_bound=20)
    reaction.add_metabolites({a: -1, b: 1})
    reaction.gene_reaction_rule = "G1"
    model.add_reactions([reaction])
    model.objective = reaction
    sbml = tmp_path / "model.xml"
    write_sbml_model(model, str(sbml))

    paths = MODULE.export_model_tables(sbml, "fixture", tmp_path / "tables")
    assert len(paths) == 4
    with paths[0].open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["lower_bound"] == "-10"
    assert rows[0]["upper_bound"] == "20"
    assert rows[0]["gpr"] == "G1"
    assert json.loads(rows[0]["metabolite_stoichiometry"]) == {"a_c": -1.0, "b_c": 1.0}
