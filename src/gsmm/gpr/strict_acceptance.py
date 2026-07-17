"""Hard gates for conservative Stage-1 B-supported GPR decisions.

This module deliberately optimizes for specificity, not coverage.  It never
turns one-way hits, near-best paralogs, EC-only evidence, or conflicting
reference Boolean rules into accepted GPRs.
"""

from __future__ import annotations

import ast
import re
from dataclasses import dataclass
from typing import Iterable


@dataclass(frozen=True)
class StrictThresholds:
    minimum_identity: float = 40.0
    minimum_query_coverage: float = 70.0
    minimum_subject_coverage: float = 70.0
    maximum_near_best_count: int = 1


def canonical_gpr_topology(rule: str) -> object:
    """Return a commutative, associative canonical representation of a GPR."""
    from cobra.core.gene import GPR

    parsed = GPR.from_string(rule)

    def visit(node: ast.AST) -> object:
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Expression):
            return visit(node.body)
        if isinstance(node, ast.BoolOp):
            operator = "and" if isinstance(node.op, ast.And) else "or"
            values: list[object] = []
            for child in node.values:
                value = visit(child)
                if isinstance(value, tuple) and value[0] == operator:
                    values.extend(value[1])
                else:
                    values.append(value)
            return operator, tuple(sorted(values, key=repr))
        raise ValueError(f"Unsupported GPR AST node: {type(node).__name__}")

    return visit(parsed.body)


def canonical_gpr_shape(rule: str) -> object:
    """Canonical Boolean structure while ignoring organism-specific leaf IDs."""
    topology = canonical_gpr_topology(rule)

    def replace(value: object) -> object:
        if isinstance(value, str):
            return "leaf"
        operator, children = value
        return operator, tuple(sorted((replace(child) for child in children), key=repr))

    return replace(topology)


def substitute_gpr_leaves(rule: str, mapping: dict[str, str]) -> str:
    """Replace complete gene tokens and return COBRA's normalized GPR text."""
    from cobra.core.gene import GPR

    result = rule
    for source in sorted(mapping, key=len, reverse=True):
        result = re.sub(
            rf"(?<![A-Za-z0-9_.:-]){re.escape(source)}(?![A-Za-z0-9_.:-])",
            lambda _match, value=mapping[source]: value,
            result,
        )
    parsed = GPR.from_string(result)
    if set(parsed.genes) != set(mapping.values()):
        raise ValueError("GPR substitution produced an unexpected leaf set")
    return str(parsed)


def strict_rbh_pass(row: dict[str, str], thresholds: StrictThresholds) -> tuple[bool, str]:
    if not row:
        return False, "Aurli1_leaf_absent_from_orthology_table"
    if row.get("classification") != "rbh" or row.get("reciprocal_best") != "true":
        return False, f"orthology_class={row.get('classification', 'missing')}"
    if int(row.get("near_best_hx_count") or 0) > thresholds.maximum_near_best_count:
        return False, "near_best_paralog_ambiguity"
    checks = (
        ("identity", float(row.get("pident") or 0), thresholds.minimum_identity),
        ("Aurli1_coverage", float(row.get("aurli1_coverage") or 0), thresholds.minimum_query_coverage),
        ("HX_coverage", float(row.get("hx_coverage") or 0), thresholds.minimum_subject_coverage),
    )
    for label, observed, minimum in checks:
        if observed < minimum:
            return False, f"{label}={observed:g}<minimum={minimum:g}"
    return True, "unique_high_coverage_RBH"


def eggnog_requires_downgrade(
    row: dict[str, str],
    *,
    independently_resolved: bool = False,
) -> tuple[bool, str]:
    """Treat an unresolved disjoint KO set as a hard veto, never an add-on."""
    comparison = row.get("comparison_class", "missing_comparison")
    if comparison == "disjoint_conflict" and not independently_resolved:
        return True, "disjoint_KO_conflict_without_independent_reaction_specific_resolution"
    if comparison in {"exact_concordance", "partial_concordance"}:
        return False, f"{comparison}_corroboration_only"
    return False, f"{comparison}_no_acceptance_expansion"


CYTOSOL_COMPATIBLE_WOLF = {"cytosol", "cytosol|nucleus", "nucleus", "cytoskeleton"}


def cytosolic_localization_conflict(row: dict[str, str]) -> tuple[bool, str]:
    """Identify strong contradictions only; WoLF PSORT is not positive proof."""
    if not row:
        return True, "localization_record_missing"
    if row.get("contains_unknown_residue") == "true":
        return True, "protein_contains_unknown_residue"
    if row.get("tmbed_signal_peptide") == "true":
        return True, "signal_peptide_conflicts_with_cytosolic_reaction"
    if row.get("tmbed_multipass") == "true":
        return True, "multipass_topology_conflicts_with_soluble_cytosolic_reaction"
    compartment = row.get("wolf_primary_compartment", "")
    if compartment not in CYTOSOL_COMPATIBLE_WOLF:
        return True, f"wolf_primary={compartment or 'missing'}_not_cytosol_compatible"
    return False, "no_strong_cytosolic_localization_conflict"


MANUAL_LIPID_PATTERN = re.compile(
    r"pufa|polyketide|fatty.?acid|fatty.?acyl|acyl.?carrier|elongas|desatur|"
    r"triacyl|diacylglycer|glycerolipid|phosphatid|phospholip|lysophosph|"
    r"cardiolip|lipase|lipol|beta.?oxid|acyl.?coa oxidase|enoyl.?coa hydrat|"
    r"thiolase|sphing|ceramide|sterol|lanosterol|acyltransferase|"
    r"hydroxymethylglutaryl|mevalon|isopentenyl|glycerol kinase|glycerone kinase|"
    r"glycerol.?3.?phosphate dehydrogenase",
    re.IGNORECASE,
)


def requires_manual_lipid_review(
    reaction_id: str,
    reaction_name: str,
    categories: Iterable[str],
    mapped_hx_genes: Iterable[str],
    priority_lipid_genes: set[str],
) -> tuple[bool, str]:
    reasons: list[str] = []
    category_list = sorted(set(categories))
    if category_list:
        reasons.append("lipid_categories=" + ",".join(category_list))
    if MANUAL_LIPID_PATTERN.search(f"{reaction_id} {reaction_name}"):
        reasons.append("broad_lipid_name_pattern")
    priority = sorted(set(mapped_hx_genes) & priority_lipid_genes)
    if priority:
        reasons.append("priority_lipid_genes=" + ",".join(priority))
    return bool(reasons), ";".join(reasons)
