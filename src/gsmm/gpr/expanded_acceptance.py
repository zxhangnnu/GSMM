"""Boolean and evidence gates for the expanded B-supported GPR layer."""

from __future__ import annotations

import ast
from typing import Iterable


def gpr_to_dnf_branches(rule: str) -> list[frozenset[str]]:
    """Return a true DNF expansion as AND-branches of gene leaves."""
    from cobra.core.gene import GPR

    parsed = GPR.from_string(rule)

    def visit(node: ast.AST) -> list[frozenset[str]]:
        if isinstance(node, ast.Expression):
            return visit(node.body)
        if isinstance(node, ast.Name):
            return [frozenset({node.id})]
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
            branches: list[frozenset[str]] = []
            for child in node.values:
                branches.extend(visit(child))
            return branches
        if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.And):
            product = [frozenset()]
            for child in node.values:
                child_branches = visit(child)
                product = [left | right for left in product for right in child_branches]
            return product
        raise ValueError(f"Unsupported GPR node: {type(node).__name__}")

    branches = visit(parsed.body)
    return sorted(set(branches), key=lambda branch: (len(branch), tuple(sorted(branch))))


def render_dnf(branches: Iterable[Iterable[str]]) -> str:
    """Render complete HX branches with COBRApy's normalized Boolean syntax."""
    from cobra.core.gene import GPR

    normalized = sorted(
        {tuple(sorted(set(branch))) for branch in branches if set(branch)},
        key=lambda branch: (len(branch), branch),
    )
    if not normalized:
        return ""
    parts = [gene_ids[0] if len(gene_ids) == 1 else "(" + " and ".join(gene_ids) + ")" for gene_ids in normalized]
    return str(GPR.from_string(" or ".join(parts)))


def localization_compatible(compartments: tuple[str, ...], row: dict[str, str]) -> tuple[bool, str]:
    """Require positive organelle evidence outside the cytosol."""
    if not row:
        return False, "localization_missing"
    if row.get("contains_unknown_residue") == "true":
        return False, "unknown_residue"
    wolf = row.get("wolf_primary_compartment", "")
    signal = row.get("tmbed_signal_peptide") == "true"
    any_tm = row.get("tmbed_any_tm") == "true"
    multipass = row.get("tmbed_multipass") == "true"
    if compartments == ("c",):
        if signal or multipass:
            return False, "secretory_or_multipass_conflict_with_cytosol"
        if wolf not in {"cytosol", "cytosol|nucleus", "nucleus", "cytoskeleton"}:
            return False, f"wolf={wolf}_not_cytosol_compatible"
        return True, "cytosolic_no_strong_conflict"
    if compartments == ("m",):
        return ("mitochondrion" in wolf and not signal, "positive_mitochondrial_wolf" if "mitochondrion" in wolf and not signal else "mitochondrial_positive_evidence_missing_or_SP_conflict")
    if compartments == ("x",):
        return ("peroxisome" in wolf and not signal, "positive_peroxisomal_wolf" if "peroxisome" in wolf and not signal else "peroxisomal_positive_evidence_missing_or_SP_conflict")
    if compartments == ("e",):
        passed = wolf == "extracellular" and signal
        return passed, "extracellular_plus_signal_peptide" if passed else "extracellular_positive_evidence_missing"
    if compartments == ("c", "e"):
        passed = wolf in {"plasma_membrane", "extracellular"} and (any_tm or signal)
        return passed, "positive_cell_boundary_topology" if passed else "cell_boundary_positive_evidence_missing"
    if compartments in {("c", "m"), ("i", "m")}:
        passed = "mitochondrion" in wolf and any_tm and not signal
        return passed, "positive_mitochondrial_membrane_topology" if passed else "mitochondrial_membrane_positive_evidence_missing"
    if compartments == ("c", "x"):
        passed = "peroxisome" in wolf and any_tm and not signal
        return passed, "positive_peroxisomal_membrane_topology" if passed else "peroxisomal_membrane_positive_evidence_missing"
    return False, f"compartment_context_requires_manual_review:{','.join(compartments)}"


def choose_leaf_candidate(candidates: list[dict[str, object]]) -> tuple[dict[str, object] | None, str]:
    """Use unique Aurli-RBH convergence first, otherwise one unique multi-source candidate."""
    rbh = [row for row in candidates if row.get("aurli_rbh_convergence")]
    if len(rbh) == 1:
        return rbh[0], "unique_T66_KO_plus_Aurli_RBH_convergence"
    if len(rbh) > 1:
        return None, "multiple_RBH_convergent_paralogs"
    multi = [row for row in candidates if row.get("ko_eggnog_swiss_convergence")]
    if len(multi) == 1:
        return multi[0], "unique_T66_KO_plus_Kofam_eggnog_SwissProt_convergence"
    if len(multi) > 1:
        return None, "multiple_multi_source_paralogs"
    return None, "no_candidate_with_two_independent_evidence_paths"
