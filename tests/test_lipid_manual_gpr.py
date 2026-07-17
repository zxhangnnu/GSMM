from types import SimpleNamespace
from pathlib import Path
import csv

from gsmm.gpr.lipid_manual import (
    adjudicate_lipid_reaction,
    infer_carrier_and_specificity,
    in_lipid_manual_scope,
)


def reaction(identifier, name="x", genes=(), chemistry=""):
    return SimpleNamespace(
        reaction_id=identifier, reaction_name=name, genes=tuple(genes),
        chemistry_signature=chemistry,
    )


def test_only_verified_fas_and_separate_pptase_are_accepted():
    fas = adjudicate_lipid_reaction(reaction("AUR0590", genes=("T66004311.1",)), ())
    ppt = adjudicate_lipid_reaction(reaction("AUR1141"), ())
    assert (fas.proposed_gpr, fas.acceptance_state) == ("A3492", "accepted")
    assert (ppt.proposed_gpr, ppt.acceptance_state) == ("A4585", "accepted")


def test_pfa_is_a_system_gate_but_delta5_and_specificity_limited_families_stay_unresolved():
    pfa = adjudicate_lipid_reaction(reaction("AUR1478"), ("PUFA_synthase",))
    delta5 = adjudicate_lipid_reaction(reaction("AUR1177"), ("DES",))
    beta = adjudicate_lipid_reaction(reaction("AUR1601"), ("beta_oxidation",))
    assert pfa.proposed_gpr == "A1592 and A1593 and A1117"
    assert pfa.acceptance_state == "accepted"
    assert pfa.override_type == "PUFA_processive_complex_system_level_gate"
    assert delta5.acceptance_state == beta.acceptance_state == "unresolved"
    assert delta5.proposed_gpr == "A5946"
    assert delta5.traceable_alias_ids == "A5946_delta5DES_split_candidate"


def test_scope_includes_all_multifunctional_fas_steps_and_carrier_is_explicit():
    fas = reaction("AUR0592", genes=("T66004311.1",), chemistry="-1*C00229;-1*C01209")
    assert in_lipid_manual_scope(fas, ())
    carrier, specificity = infer_carrier_and_specificity(fas)
    assert carrier == "ACP"
    assert "c00229" in specificity


def test_actual_ivs_policy_accepts_only_fas_steps_and_separate_pptase():
    from gsmm.gpr.multimodel import lipid_categories, parse_sbml_templates

    root = Path(__file__).resolve().parents[1]
    audit = parse_sbml_templates(
        root / "data/external/hx308/reference_models/models/iVS1191.xml", "iVS1191"
    )
    verdicts = {
        item.reaction_id: adjudicate_lipid_reaction(item, lipid_categories(item))
        for item in audit.reactions
        if in_lipid_manual_scope(item, lipid_categories(item))
    }
    accepted = {key: value.proposed_gpr for key, value in verdicts.items() if value.acceptance_state == "accepted"}
    assert len(accepted) == 114
    assert accepted["AUR1141"] == "A4585"
    assert {gpr for reaction_id, gpr in accepted.items() if reaction_id != "AUR1141"} == {
        "A3492", "A1592 and A1593 and A1117"
    }
    assert sum(
        "PUFA_synthase" in lipid_categories(item) and verdicts[item.reaction_id].acceptance_state == "accepted"
        for item in audit.reactions if item.reaction_id in verdicts
    ) == 78
    assert verdicts["AUR1177"].acceptance_state == verdicts["AUR1178"].acceptance_state == "unresolved"


def test_generated_pptase_dependency_is_separate_from_pfa_gprs():
    root = Path(__file__).resolve().parents[1]
    with (root / "config/hx308_stage1_enzyme_dependencies.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert all(
        row["dependency_type"] != "PUFA_pathway_complex_provenance_not_elementary_reaction_GPR"
        for row in rows
    )
    pptase = [row for row in rows if row["gene_id"] == "A4585"]
    assert len(pptase) == 1 and pptase[0]["reaction_id"] == "AUR1141"
