from __future__ import annotations

from gsmm.model_build.v02_balance_repair import (
    LIPID_PSEUDO_METABOLITE_IDS,
    MEMOTE_BALANCE_REACTION_IDS,
    TAG_POOL_METABOLITE_IDS,
    TARGET_REACTION_IDS,
    replace_acyl_placeholder,
    scaled_pool_formula,
)


def test_target_set_is_exact_and_reactions_are_retained() -> None:
    assert TARGET_REACTION_IDS == (
        "AUR0568",
        "AUR1079",
        "AUR1150",
        "AUR1161",
        "AUR2031",
        "AUR2032",
    )
    assert len(set(TARGET_REACTION_IDS)) == 6
    assert MEMOTE_BALANCE_REACTION_IDS == TARGET_REACTION_IDS + ("tag_te",)
    assert TAG_POOL_METABOLITE_IDS == ("tag[c]", "tag[e]")


def test_average_acyl_formula_substitution() -> None:
    assert replace_acyl_placeholder("CO2R") == "C18.112H30.848O2"
    assert (
        replace_acyl_placeholder("C22H31N7O17P3SR")
        == "C39.112H61.848N7O17P3S"
    )
    assert replace_acyl_placeholder("C6H5O6R3") == "C57.336H97.544O6"
    assert scaled_pool_formula("CO2R") == "C2264H3856O250"
    assert (
        scaled_pool_formula("C22H31N7O17P3SR")
        == "C4889H7731N875O2125P375S125"
    )


def test_lipid_component_is_frozen_and_excludes_nonlipid_r_groups() -> None:
    assert len(LIPID_PSEUDO_METABOLITE_IDS) == 54
    assert "t66fa[c]" in LIPID_PSEUDO_METABOLITE_IDS
    assert "t66acylcoa[c]" in LIPID_PSEUDO_METABOLITE_IDS
    assert "ferrib5[c]" not in LIPID_PSEUDO_METABOLITE_IDS
    assert "ferrob5[c]" not in LIPID_PSEUDO_METABOLITE_IDS
