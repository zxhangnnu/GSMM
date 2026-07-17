"""Explicit Stage-1 lipid GPR adjudication policy.

Only two mechanisms are currently accepted automatically by this policy:
the verified single-chain type-I FAS A3492 on reactions carried by the same
iVS1191 multifunctional template protein, and the separate A4585 holo-ACP
activation reaction. Everything requiring chain, double-bond, organelle, or
lipase-substrate specificity remains unresolved.
"""

from __future__ import annotations

import re
from dataclasses import dataclass


FAS_TEMPLATE_LEAF = "T66004311.1"
PPTASE_REACTION_ID = "AUR1141"
DELTA5_REACTION_IDS = {"AUR1177", "AUR1178"}
LIPID_SCOPE_CATEGORIES = {
    "PUFA_synthase", "FAS", "ELO", "DES", "TAG", "PL", "lipolysis", "beta_oxidation"
}


@dataclass(frozen=True)
class LipidVerdict:
    proposed_gpr: str
    acceptance_state: str
    evidence_grade: str
    override_type: str
    traceable_alias_ids: str
    rationale_code: str


def in_lipid_manual_scope(reaction: object, categories: tuple[str, ...]) -> bool:
    return bool(
        set(categories) & LIPID_SCOPE_CATEGORIES
        or FAS_TEMPLATE_LEAF in reaction.genes
        or reaction.reaction_id == PPTASE_REACTION_ID
        or reaction.reaction_id in DELTA5_REACTION_IDS
    )


def adjudicate_lipid_reaction(reaction: object, categories: tuple[str, ...]) -> LipidVerdict:
    if FAS_TEMPLATE_LEAF in reaction.genes:
        return LipidVerdict(
            "A3492", "accepted", "B_supported", "single_chain_type_I_FAS_domain_step", "",
            "A3492_full_length_single_chain_FAS_and_same_multifunctional_template_leaf",
        )
    if reaction.reaction_id == PPTASE_REACTION_ID:
        return LipidVerdict(
            "A4585", "accepted", "A_curated", "independent_holo_ACP_activation", "",
            "A4585_curated_PPTase_with_matching_domains_and_separate_activation_chemistry",
        )
    if "PUFA_synthase" in categories:
        return LipidVerdict(
            "A1592 and A1593 and A1117", "accepted", "B_supported",
            "PUFA_processive_complex_system_level_gate",
            "A1593_reannotated_candidate;A1117_reannotated_candidate_minus_G_at_132498",
            "PfaABC_processive_complex_independently_reconstructed_system_gate",
        )
    if reaction.reaction_id in DELTA5_REACTION_IDS:
        return LipidVerdict(
            "A5946", "unresolved", "C_candidate", "delta5_split_gene_model_candidate",
            "A5946_delta5DES_split_candidate",
            "A5946_parent_is_false_fusion_risk_and_eggNOG_disjoint_conflict",
        )
    category = next((item for item in categories if item in LIPID_SCOPE_CATEGORIES), "lipid")
    return LipidVerdict(
        "", "unresolved", "C_candidate", f"{category}_reaction_specific_manual_review", "",
        {
            "ELO": "elongase_chain_and_double_bond_substrate_specificity_unresolved",
            "DES": "desaturase_regioselectivity_electron_donor_and_membrane_context_unresolved",
            "TAG": "TAG_acyl_donor_sn_position_or_lipase_substrate_specificity_unresolved",
            "PL": "phospholipid_headgroup_acyl_position_and_compartment_specificity_unresolved",
            "lipolysis": "lipase_or_thioesterase_substrate_class_and_direction_unresolved",
            "beta_oxidation": "beta_oxidation_chain_length_and_mitochondrial_peroxisomal_assignment_unresolved",
            "FAS": "FAS_reaction_not_supported_by_A3492_multifunctional_template_leaf",
        }.get(category, "lipid_reaction_requires_manual_review"),
    )


def infer_carrier_and_specificity(reaction: object, equation: str = "") -> tuple[str, str]:
    text = f"{reaction.reaction_id} {reaction.reaction_name} {reaction.chemistry_signature} {equation}"
    lower = text.lower()
    carriers = []
    if "acp" in lower or "c00229" in lower or "c01209" in lower:
        carriers.append("ACP")
    if "coa" in lower or "c00010" in lower:
        carriers.append("CoA")
    if any(token in lower for token in ("phosphatid", "phospholip", "cardiolip", "lysophosph")):
        carriers.append("phospholipid")
    if "sterol" in lower or "cholesterol" in lower:
        carriers.append("sterol")
    custom = sorted(set(re.findall(r"c\d+(?:\(\d+\))?[a-z]*acp|mnxm\d+|c\d+", lower)))
    specificity = reaction.reaction_name
    if equation:
        specificity += "; equation=" + equation
    if custom:
        specificity += "; metabolite_ids=" + ",".join(custom)
    return ";".join(dict.fromkeys(carriers)) or "small_molecule_or_unresolved", specificity
