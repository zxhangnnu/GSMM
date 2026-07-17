from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/audit_hx308_mnxref_repair_candidates.py"
SPEC = importlib.util.spec_from_file_location("audit_hx308_mnxref_repair_candidates", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def write(path: Path, value: str) -> Path:
    path.write_text(value, encoding="utf-8")
    return path


def create_model(path: Path) -> None:
    from cobra import Metabolite, Model, Reaction
    from cobra.io import write_sbml_model

    model = Model("mnxref_audit_fixture")
    a = Metabolite("a_c", formula="H2O", charge=0, compartment="c")
    b = Metabolite("b_c", formula="H", charge=0, compartment="c")
    a.annotation["kegg.compound"] = "C00001"
    b.annotation["kegg.compound"] = "C00002"
    disabled = Reaction("DISABLED")
    disabled.add_metabolites({a: -1, b: 2})
    disabled.bounds = (0, 0)
    disabled.annotation.update({
        "hx308.simulation_active": "false",
        "hx308.union_source_model": "iCS1079",
        "hx308.union_source_reaction_id": "RXN_FIX",
        "hx308.union_cluster_id": "RC_FIX",
    })
    active = Reaction("ACTIVE")
    active.add_metabolites({a: -1, b: 2})
    active.bounds = (0, 1000)
    active.annotation["hx308.simulation_active"] = "true"
    model.add_reactions([disabled, active])
    write_sbml_model(model, str(path))


def create_fixture(tmp_path: Path) -> dict[str, Path]:
    model = tmp_path / "model.xml"
    create_model(model)
    template = write(
        tmp_path / "templates.tsv",
        "template_model\ttemplate_reaction_id\treaction_cluster_id\t"
        "bigg_reaction_ids\tkegg_reaction_ids\tmetanetx_reaction_ids\t"
        "chemistry_signature\n"
        "iCS1079\tRXN_FIX\tRC_FIX\tRXN_FIX\t\tMNXR1\t"
        "-1*C00001;2*C00002\n",
    )
    chem_xref = write(
        tmp_path / "chem_xref.tsv",
        "#source\tMNX_ID\tdescription\n"
        "kegg.compound:C00001\tMNXM1\tignored name\n"
        "kegg.compound:C00002\tMNXM2\tignored name\n",
    )
    chem_prop = write(
        tmp_path / "chem_prop.tsv",
        "#MNX_ID\tname\treference\tformula\tcharge\tmass\n"
        "MNXM1\twater\tchebi:1\tH2O\t0\t18\n"
        "MNXM2\thydrogen\tchebi:2\tH\t0\t1\n",
    )
    reac_xref = write(
        tmp_path / "reac_xref.tsv",
        "#source\tMNX_ID\tdescription\n"
        "bigg.reaction:RXN_FIX\tMNXR1\tignored reaction name\n",
    )
    reac_prop = write(
        tmp_path / "reac_prop.tsv",
        "#MNX_ID\tequation\treference\tEC\tbalanced\ttransport\n"
        "MNXR1\t1 MNXM1@MNXD1 = 2 MNXM2@MNXD1\trhea:1\t\tB\t\n",
    )
    return {
        "model_path": model,
        "template_ledger_path": template,
        "chem_xref_path": chem_xref,
        "chem_prop_path": chem_prop,
        "reac_xref_path": reac_xref,
        "reac_prop_path": reac_prop,
    }


def test_audit_emits_one_exact_identifier_only_row_per_disabled_reaction(
    tmp_path: Path,
) -> None:
    rows, summary = MODULE.audit_mnxref_candidates(**create_fixture(tmp_path))

    assert len(rows) == 1
    row = rows[0]
    assert row["model_reaction_id"] == "DISABLED"
    assert "bigg.reaction:RXN_FIX=one_to_one:MNXR1" in row["reaction_xref"]
    assert "MNXR1=one_to_one:MNXR1" in row["reaction_xref"]
    assert "kegg.compound:C00001=one_to_one" in row["compound_xref"]
    assert row["mnx_reaction_id"] == "MNXR1"
    assert row["equation_match"] == "true"
    assert row["balanced"] == "true"
    assert row["transport"] == "false"
    assert row["direction_supported"] == "false"
    assert row["state"] == "exact_undirected_chemistry_match"
    assert summary["counts"]["disabled_model_reactions"] == 1
    assert summary["policy"] == {
        "exact_identifiers_only": True,
        "name_join_used": False,
        "mnxref_equations_undirected": True,
        "direction_supported": False,
        "mnxref_direction_used_for_bounds": False,
        "model_mutated": False,
    }


def test_split_compound_mapping_stays_ambiguous_and_outputs_are_auditable(
    tmp_path: Path,
) -> None:
    paths = create_fixture(tmp_path)
    with paths["chem_xref_path"].open("a", encoding="utf-8") as handle:
        handle.write("kegg.compound:C00001\tMNXM9\tsplit identity\n")
    with paths["chem_prop_path"].open("a", encoding="utf-8") as handle:
        handle.write("MNXM9\tother\tchebi:9\tH2O\t0\t18\n")
    rows, summary = MODULE.audit_mnxref_candidates(**paths)
    output = tmp_path / "audit.tsv"
    summary_path = tmp_path / "summary.json"
    MODULE.write_outputs(rows, summary, output, summary_path)

    assert rows[0]["equation_match"] == "not_tested"
    assert rows[0]["state"] == "compound_xref_unresolved_or_ambiguous"
    assert "ambiguous_split" in rows[0]["compound_xref"]
    with output.open(encoding="utf-8", newline="") as handle:
        written = list(csv.DictReader(handle, delimiter="\t"))
    assert len(written) == 1
    assert written[0]["direction_supported"] == "false"
    assert json.loads(summary_path.read_text(encoding="utf-8"))["counts"][
        "output_rows"
    ] == 1
