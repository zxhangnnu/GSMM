from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pytest
from cobra import Metabolite, Model, Reaction


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_baseline import (  # noqa: E402
    build_reaction_baseline,
    classify_balance,
    load_priority_rules,
    validate_v01_artifacts,
)


def reaction(
    identifier: str,
    left: Metabolite,
    right: Metabolite,
    *,
    coefficient: float = 1,
    name: str = "",
) -> Reaction:
    item = Reaction(identifier, name=name, lower_bound=0, upper_bound=1000)
    item.add_metabolites({left: -1, right: coefficient})
    item.annotation = {
        "hx308.union_source_model": "fixture-model",
        "hx308.union_source_reaction_id": identifier,
        "hx308.union_cluster_id": f"cluster-{identifier}",
    }
    return item


def fixture_models() -> tuple[Model, Model]:
    model = Model("full")
    a = Metabolite("a_c", formula="C", charge=0, compartment="c")
    b = Metabolite("b_c", formula="C", charge=0, compartment="c")
    c = Metabolite("c_c", formula="C", charge=0, compartment="c")
    d = Metabolite("d_c", formula="C", charge=0, compartment="c")
    e = Metabolite("e_c", formula="C", charge=0, compartment="c")
    f = Metabolite("f_c", formula="C", charge=0, compartment="c")
    active = reaction("R_ACTIVE", a, b)
    active.gene_reaction_rule = "G1"
    bad = reaction("R_BAD", b, c, coefficient=2)
    lipid = reaction("R_LIPID", c, d, name="fatty acid activation")
    candidate = reaction("R_CAND", e, f)
    candidate.bounds = (0, 0)
    model.add_reactions([active, bad, lipid, candidate])
    simulation = model.copy()
    simulation.remove_reactions(["R_CAND"])
    return model, simulation


def decision() -> dict[str, str]:
    return {
        "decision_id": "D1",
        "reaction_id": "R_CAND",
        "source_model": "fixture-model",
        "source_reaction_id": "R_CAND",
        "reaction_cluster_id": "cluster-R_CAND",
        "proposed_gpr": "G2",
        "candidate_database_ids": "RHEA:1",
        "incomplete_complex_gate": "PASS_no_incomplete_complex_logic",
        "chemistry_decision": "unresolved_retained_disabled",
        "reactivation_decision": "not_eligible",
        "reason_codes": "fixture_reason",
    }


def test_classify_balance_separates_balanced_unbalanced_and_generic() -> None:
    a = Metabolite("a_c", formula="C", charge=0, compartment="c")
    b = Metabolite("b_c", formula="C", charge=0, compartment="c")
    balanced = reaction("R1", a, b)
    unbalanced = reaction("R2", a, b, coefficient=2)
    generic = reaction(
        "R3",
        Metabolite("g_c", formula="C2H3R", charge=0, compartment="c"),
        Metabolite("h_c", formula="C2H3R", charge=0, compartment="c"),
    )

    assert classify_balance(balanced) == ("balanced", "balanced")
    assert classify_balance(unbalanced) == ("unbalanced", "balanced")
    assert classify_balance(generic) == ("incomplete_generic_formula", "balanced")


def test_reaction_baseline_is_complete_and_prioritizes_frozen_qa() -> None:
    full, simulation = fixture_models()
    tasks = [
        {
            "task_id": "T_PASS",
            "status": "PASS",
            "required_for_release": "true",
            "target_ids": "b_c",
            "details": "",
        },
        {
            "task_id": "T_DIRECT",
            "status": "PASS",
            "required_for_release": "true",
            "target_ids": "R_ACTIVE",
            "details": "",
        },
        {
            "task_id": "T_PENDING",
            "status": "NOT_CONFIGURED",
            "required_for_release": "true",
            "target_ids": "f_c",
            "details": "R_LIPID is also named in the audit",
        },
    ]
    memote = {
        "mass_balance_failures": ["R_BAD"],
        "blocked_reactions": ["R_LIPID"],
        "stoichiometric_cycle_reactions": ["R_BAD"],
        "energy_cycle_reactions": [],
    }
    rows = build_reaction_baseline(
        full,
        simulation,
        [decision()],
        tasks,
        memote,
        load_priority_rules(ROOT / "config/hx308_v02_priority_rules.tsv"),
    )
    by_id = {row["reaction_id"]: row for row in rows}

    assert len(rows) == 4
    assert by_id["R_BAD"]["priority"] == "P0"
    assert by_id["R_BAD"]["mass_balance_status"] == "unbalanced"
    assert by_id["R_ACTIVE"]["priority"] == "P0"
    assert "T_DIRECT" in by_id["R_ACTIVE"]["priority_reason"]
    assert "outside current P0/P1" not in by_id["R_ACTIVE"]["priority_reason"]
    assert "T_PASS:target_metabolite_adjacent" in by_id["R_ACTIVE"]["task_link_methods"]
    assert by_id["R_LIPID"]["priority"] == "P1"
    assert by_id["R_LIPID"]["target_modules"] == "lipid_metabolism"
    assert by_id["R_CAND"]["in_v01_high_confidence"] == "not_applicable"
    assert by_id["R_CAND"]["simulation_status"] == "inactive_retained"
    assert by_id["R_CAND"]["candidate_gpr"] == "G2"
    assert by_id["R_LIPID"]["not_configured_task_ids"] == "T_PENDING"
    assert by_id["R_LIPID"]["task_link_methods"] == (
        "T_PENDING:explicit_reaction_mentioned_in_task_details"
    )


def test_reaction_baseline_rejects_duplicate_decisions() -> None:
    full, simulation = fixture_models()
    with pytest.raises(ValueError, match="Duplicate v0.1 chemistry decision"):
        build_reaction_baseline(
            full,
            simulation,
            [decision(), decision()],
            [],
            {
                "mass_balance_failures": [],
                "blocked_reactions": [],
                "stoichiometric_cycle_reactions": [],
                "energy_cycle_reactions": [],
            },
            load_priority_rules(ROOT / "config/hx308_v02_priority_rules.tsv"),
        )


def test_lipid_priority_rule_does_not_capture_aminoacyl_trna() -> None:
    rules = load_priority_rules(ROOT / "config/hx308_v02_priority_rules.tsv")
    lipid_rule = next(rule for rule in rules if rule["rule_id"] == "P1_LIPID")
    pattern = lipid_rule["compiled_pattern"]

    assert pattern.search("long-chain acyl-CoA synthetase")
    assert pattern.search("phosphatidylcholine remodeling")
    assert not pattern.search("aminoacyl-tRNA synthetase")
    assert not pattern.search("hydroxyacylglutathione hydrolase")

    pufa_rule = next(rule for rule in rules if rule["rule_id"] == "P1_PUFA")
    assert pufa_rule["compiled_pattern"].search("DHA transport")
    assert not pufa_rule["compiled_pattern"].search("DNA repair protein")
    assert not pufa_rule["compiled_pattern"].search("isopropenylmethyloxepan")


def test_lfs_pointer_identity_can_validate_without_lfs_client(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    bundle = root / "models/hx308/stage1/v0.1"
    artifact = bundle / "models/model.xml"
    artifact.parent.mkdir(parents=True)
    content = b"<sbml>materialized upstream content</sbml>\n"
    digest = hashlib.sha256(content).hexdigest()
    artifact.write_text(
        "version https://git-lfs.github.com/spec/v1\n"
        f"oid sha256:{digest}\n"
        f"size {len(content)}\n",
        encoding="utf-8",
    )
    manifest = {
        "artifacts": {
            "model": {
                "path": "models/model.xml",
                "sha256": digest,
                "bytes": len(content),
            }
        }
    }

    result = validate_v01_artifacts(bundle, manifest)
    assert result[0]["validation"] == "PASS_pointer_identity"
    assert result[0]["storage_state"] == "git_lfs_pointer_not_materialized"
