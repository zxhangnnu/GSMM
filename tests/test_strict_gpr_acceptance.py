from gsmm.gpr.strict_acceptance import (
    StrictThresholds,
    canonical_gpr_shape,
    canonical_gpr_topology,
    cytosolic_localization_conflict,
    eggnog_requires_downgrade,
    requires_manual_lipid_review,
    strict_rbh_pass,
    substitute_gpr_leaves,
)


def test_canonical_topology_ignores_parentheses_and_commutative_order():
    assert canonical_gpr_topology("A and (B or C)") == canonical_gpr_topology("(C or B) and A")
    assert canonical_gpr_topology("A and (B or C)") != canonical_gpr_topology("(A and B) or C")
    assert canonical_gpr_shape("A or B") == canonical_gpr_shape("X or Y")
    assert canonical_gpr_shape("A or B") != canonical_gpr_shape("X")


def test_substitution_is_token_safe_and_normalized():
    rule = substitute_gpr_leaves(
        "Aurli1_10 or Aurli1_100", {"Aurli1_10": "A10", "Aurli1_100": "A100"}
    )
    assert set(rule.replace("(", "").replace(")", "").split(" or ")) == {"A10", "A100"}


def test_strict_rbh_rejects_near_best_and_partial_hits():
    base = {
        "classification": "rbh", "reciprocal_best": "true", "near_best_hx_count": "1",
        "pident": "55", "aurli1_coverage": "90", "hx_coverage": "85",
    }
    assert strict_rbh_pass(base, StrictThresholds())[0]
    assert not strict_rbh_pass({**base, "near_best_hx_count": "2"}, StrictThresholds())[0]
    assert not strict_rbh_pass({**base, "hx_coverage": "69.9"}, StrictThresholds())[0]
    assert not strict_rbh_pass({**base, "classification": "one_way"}, StrictThresholds())[0]


def test_eggnog_disjoint_conflict_is_a_hard_downgrade_without_resolution():
    assert eggnog_requires_downgrade({"comparison_class": "disjoint_conflict"})[0]
    assert not eggnog_requires_downgrade(
        {"comparison_class": "disjoint_conflict"}, independently_resolved=True
    )[0]
    assert not eggnog_requires_downgrade({"comparison_class": "partial_concordance"})[0]


def test_localization_gate_uses_strong_conflicts():
    compatible = {
        "contains_unknown_residue": "false", "tmbed_signal_peptide": "false",
        "tmbed_multipass": "false", "wolf_primary_compartment": "cytosol",
    }
    assert not cytosolic_localization_conflict(compatible)[0]
    assert cytosolic_localization_conflict({**compatible, "tmbed_multipass": "true"})[0]
    assert cytosolic_localization_conflict({**compatible, "wolf_primary_compartment": "mitochondrion"})[0]


def test_lipid_gate_catches_priority_gene_even_when_name_is_generic():
    assert requires_manual_lipid_review("R1", "generic reaction", (), ["A3492"], {"A3492"})[0]
    assert requires_manual_lipid_review("R2", "lanosterol reductase", (), [], set())[0]
    assert requires_manual_lipid_review("R2b", "mevalonate kinase", (), [], set())[0]
    assert requires_manual_lipid_review("R2c", "glycerol-3-phosphate dehydrogenase", (), [], set())[0]
    assert not requires_manual_lipid_review("R3", "ribose isomerase", (), ["A1"], {"A3492"})[0]
