#!/usr/bin/env python3
"""Build a conventional high-recall draft GPR ledger from three templates.

Stage-1 sequence annotation confidence 2 is sufficient for a draft candidate.
Evidence convergence is recorded as a curated flag, not used as an automatic
admission requirement.  Complex Boolean logic is never completed by invention:
only fully mapped original AND branches are emitted as a complete GPR.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import itertools
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.expanded_acceptance import gpr_to_dnf_branches, render_dnf  # noqa: E402


FIELDS = (
    "reaction_cluster_id", "template_model", "template_reaction_id", "template_reaction_name",
    "template_gpr", "template_boolean_profile", "lipid_categories", "draft_gpr",
    "gpr_completeness", "complete_branch_count", "template_branch_count", "missing_template_leaves",
    "mapped_template_leaves", "draft_gene_ids", "draft_gene_count", "confidence", "evidence",
    "curated_flag", "review_status", "simulation_active_recommendation", "manual_lipid_override",
    "source_candidate_rows", "notes",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def split_ids(value: str) -> set[str]:
    return {item for item in re.split(r"[;,]", value or "") if item and item != "-"}


def gene_ids(rule: str) -> set[str]:
    return set(re.findall(r"\bA\d+\b", rule or ""))


def leaf_candidates(rows: list[dict[str, str]]) -> dict[str, set[str]]:
    result: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        if row["template_leaf_id"]:
            result[row["template_leaf_id"]].add(row["hx_gene_id"])
    return result


def reaction_level_candidates(rows: list[dict[str, str]]) -> set[str]:
    """Candidates mapped to reaction chemistry but not a specific complex leaf."""
    return {
        row["hx_gene_id"] for row in rows
        if not row["template_leaf_id"] and (
            row["mapping_basis"].startswith("HX_KO_to_KEGG_reaction")
            or row["mapping_basis"].startswith("HX_KO_to_EC_candidate")
            or row["mapping_basis"] == "manual_lipid_gene_model_audit_candidate"
        )
    }


def mapped_dnf(
    template_gpr: str, candidates: dict[str, set[str]],
) -> tuple[list[list[str]], set[str], set[str], int]:
    if not template_gpr:
        return [], set(), set(), 0
    branches = gpr_to_dnf_branches(template_gpr)
    complete: list[list[str]] = []
    mapped: set[str] = set()
    missing: set[str] = set()
    for branch in branches:
        candidate_sets = []
        branch_missing = []
        for leaf in sorted(branch):
            genes = sorted(candidates.get(leaf, set()))
            if genes:
                mapped.add(leaf)
                candidate_sets.append(genes)
            else:
                missing.add(leaf)
                branch_missing.append(leaf)
        if not branch_missing:
            # As in the curated layer, do not allow one HX gene to silently
            # satisfy two different original complex leaves.
            complete.extend(
                list(product) for product in itertools.product(*candidate_sets)
                if len(set(product)) == len(product)
            )
    if not complete and mapped and not missing and any(len(branch) > 1 for branch in branches):
        missing.add("DISTINCT_HX_SUBUNIT_ASSIGNMENT")
    return complete, mapped, missing, len(branches)


def evidence_classes(rows: list[dict[str, str]]) -> set[str]:
    classes = set()
    for row in rows:
        basis = row["mapping_basis"]
        if basis == "Aurli1_direct_RBH_candidate":
            classes.add("RBH")
        elif basis == "Aurli1_near_best_paralog_candidate":
            classes.add("near_best_paralog")
        elif basis == "Aurli1_one_way_best_hit_candidate":
            classes.add("one_way_orthology")
        elif basis == "iVS1191_leaf_shared_KO_candidate":
            classes.add("template_leaf_KO")
        elif basis.startswith("HX_KO_to_EC_candidate"):
            classes.add("reaction_EC")
        elif basis.startswith("HX_KO_to_KEGG_reaction"):
            classes.add("reaction_KEGG")
        elif basis == "manual_lipid_gene_model_audit_candidate":
            classes.add("manual_lipid_annotation")
        else:
            classes.add(basis)
    return classes


def confidence_score(
    rows: list[dict[str, str]], classes: set[str], complete: bool, manual_lipid: bool,
    supplemental_strong: bool,
) -> int:
    if manual_lipid:
        return 4
    if not rows and not classes:
        return 0
    independent = len(classes & {
        "RBH", "template_leaf_KO", "reaction_EC", "reaction_KEGG", "manual_lipid_annotation",
        "full_KO_template_leaf", "full_KO_reaction_KEGG", "full_KO_reaction_EC",
    })
    strong = supplemental_strong or any(
        row["evidence_status"] in {"cross_source_supported", "high_coverage", "confirmed_complete"}
        or row["orthology_quality_tier"] == "high_coverage"
        for row in rows
    )
    if complete and independent >= 2 and strong:
        return 4
    if complete and (independent >= 2 or strong):
        return 3
    # Conventional Stage-1 draft threshold: one sequence-annotation path.
    if classes:
        return 2
    return 1


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv")
    parser.add_argument("--template-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv")
    parser.add_argument("--full-ko", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv")
    parser.add_argument("--full-kegg", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv")
    parser.add_argument("--lipid-overrides", type=Path, default=ROOT / "config/hx308_stage1_lipid_overrides.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/high-recall-template")
    args = parser.parse_args()

    candidate_rows = read_tsv(args.candidate_ledger)
    templates = read_tsv(args.template_ledger)
    full_ko_rows = read_tsv(args.full_ko)
    full_kegg_rows = read_tsv(args.full_kegg)
    lipid_rows = read_tsv(args.lipid_overrides)
    accepted_lipid = {
        row["reaction_id"]: row for row in lipid_rows if row["acceptance_state"] == "accepted"
    }
    if len(accepted_lipid) != 114:
        raise ValueError(f"Expected 114 accepted manual lipid overrides, got {len(accepted_lipid)}")

    by_template: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in candidate_rows:
        by_template[(row["template_model"], row["template_reaction_id"])].append(row)

    full_genes_by_ko: dict[str, set[str]] = defaultdict(set)
    full_status_by_gene: dict[str, set[str]] = defaultdict(set)
    for row in full_ko_rows:
        full_genes_by_ko[row["ko_id"]].add(row["gene_id"])
        full_status_by_gene[row["gene_id"]].add(row["evidence_status"])
    full_genes_by_kegg_reaction: dict[str, set[str]] = defaultdict(set)
    full_genes_by_ec: dict[str, set[str]] = defaultdict(set)
    for row in full_kegg_rows:
        for reaction in split_ids(row["reaction_ids"]):
            full_genes_by_kegg_reaction[reaction].add(row["gene_id"])
        for ec_number in split_ids(row["ec_numbers"]):
            full_genes_by_ec[ec_number].add(row["gene_id"])

    outputs: list[dict[str, object]] = []
    counts: Counter[str] = Counter()
    confidence_counts: Counter[int] = Counter()
    all_draft_genes: set[str] = set()
    reactions_with_draft: set[tuple[str, str]] = set()

    for template in sorted(templates, key=lambda row: (row["template_model"], row["template_reaction_id"])):
        key = (template["template_model"], template["template_reaction_id"])
        rows = by_template.get(key, [])
        candidates = leaf_candidates(rows)
        reaction_candidates = reaction_level_candidates(rows)
        supplemental_classes: set[str] = set()
        supplemental_genes: set[str] = set()
        # Apply the full 5,473-gene KO union, including eggNOG-only KOs, to
        # every template leaf for which the three-model ledger exposes a KO.
        leaf_kos: dict[str, set[str]] = defaultdict(set)
        for row in rows:
            if row["template_leaf_id"]:
                leaf_kos[row["template_leaf_id"]].update(split_ids(row["template_leaf_ko_ids"]))
        for leaf, ko_ids in leaf_kos.items():
            additions = set().union(*(full_genes_by_ko.get(ko_id, set()) for ko_id in ko_ids)) if ko_ids else set()
            if additions:
                candidates[leaf].update(additions)
                supplemental_genes.update(additions)
                supplemental_classes.add("full_KO_template_leaf")
        for reaction_id in split_ids(template["kegg_reaction_ids"]):
            additions = full_genes_by_kegg_reaction.get(reaction_id, set())
            reaction_candidates.update(additions)
            supplemental_genes.update(additions)
            if additions:
                supplemental_classes.add("full_KO_reaction_KEGG")
        for ec_number in split_ids(template["ec_numbers"]):
            additions = full_genes_by_ec.get(ec_number, set())
            reaction_candidates.update(additions)
            supplemental_genes.update(additions)
            if additions:
                supplemental_classes.add("full_KO_reaction_EC")
        complete_branches, mapped_leaves, missing_leaves, branch_count = mapped_dnf(template["template_gpr"], candidates)
        draft_gpr = render_dnf(complete_branches)
        completeness = "no_template_GPR"
        review_status = "unresolved_no_template_GPR"
        simulation = "inactive_no_gene_rule"
        notes = "Template has no GPR; reaction-level KO/EC candidates remain annotation candidates only."

        manual_override = False
        if template["template_model"] == "iVS1191" and template["template_reaction_id"] in accepted_lipid:
            override = accepted_lipid[template["template_reaction_id"]]
            draft_gpr = override["accepted_gpr"]
            manual_override = True
            completeness = "manual_lipid_complete"
            review_status = "manual_lipid_accepted"
            simulation = "active_manual_lipid_rule"
            notes = "Accepted lipid adjudication overrides the template GPR and candidate mapping."
        elif template["template_gpr"]:
            profile = template["template_boolean_profile"].split(":", 1)[0]
            # For single enzymes and isoenzyme OR templates, reaction-level
            # KO/EC annotations are legitimate additional draft isoenzymes.
            # They are never assigned to an unlabelled AND-complex leaf.
            if profile in {"single", "or_only"} and reaction_candidates:
                draft_gpr = render_dnf([
                    *complete_branches, *([gene] for gene in sorted(reaction_candidates))
                ])
            if draft_gpr and not missing_leaves:
                completeness = "complete_GPR"
                review_status = "draft_complete_curated" if len(evidence_classes(rows)) >= 2 else "draft_complete_confidence2"
                simulation = "active_draft_GPR"
                notes = "All leaves of at least one original Boolean branch map to HX candidates; OR candidates retained and AND AST preserved."
            elif draft_gpr:
                completeness = "partial_GPR_complete_branch_plus_missing_branches"
                review_status = "draft_complete_branch_review_remaining"
                simulation = "active_supported_complete_branches_only"
                notes = "At least one original branch is complete; incomplete original branches remain explicit and are not invented."
            elif mapped_leaves:
                completeness = "incomplete_GPR"
                review_status = "draft_incomplete_missing_complex_leaf"
                simulation = "inactive_incomplete_GPR"
                notes = "Some template leaves map, but no complete original Boolean branch exists; do not create a false functional complex."
            else:
                completeness = "unmapped_GPR"
                review_status = "unresolved_no_leaf_mapping"
                simulation = "inactive_unmapped_GPR"
                notes = "No template leaf has an HX KO/RBH/annotation candidate."
        elif reaction_candidates:
            draft_gpr = render_dnf([[gene] for gene in sorted(reaction_candidates)])
            completeness = "reaction_annotation_draft_no_template_GPR"
            review_status = "draft_confidence2_no_template_boolean_rule"
            simulation = "active_reaction_annotation_draft"
            notes = "Template lacks a GPR; reaction-level KO/EC annotations are retained as conventional draft isoenzymes."

        draft_genes = gene_ids(draft_gpr)
        if draft_gpr:
            reactions_with_draft.add(key)
            all_draft_genes.update(draft_genes)
        classes = evidence_classes(rows) | supplemental_classes
        supplemental_strong = any(
            status in {"cross_source_eggnog_supported", "cross_source_supported", "eggnog_only"}
            for gene in supplemental_genes for status in full_status_by_gene.get(gene, set())
        )
        score = confidence_score(rows, classes, bool(draft_gpr), manual_override, supplemental_strong)
        confidence_counts[score] += 1
        counts[completeness] += 1
        curated = manual_override or (
            bool(draft_gpr)
            and len(classes & {
                "RBH", "template_leaf_KO", "reaction_EC", "reaction_KEGG", "manual_lipid_annotation",
                "full_KO_template_leaf", "full_KO_reaction_KEGG", "full_KO_reaction_EC",
            }) >= 2
        )
        outputs.append({
            "reaction_cluster_id": template["reaction_cluster_id"],
            "template_model": template["template_model"], "template_reaction_id": template["template_reaction_id"],
            "template_reaction_name": template["template_reaction_name"], "template_gpr": template["template_gpr"],
            "template_boolean_profile": template["template_boolean_profile"], "lipid_categories": template["lipid_categories"],
            "draft_gpr": draft_gpr, "gpr_completeness": completeness,
            "complete_branch_count": len(complete_branches), "template_branch_count": branch_count,
            "missing_template_leaves": ";".join(sorted(missing_leaves)),
            "mapped_template_leaves": ";".join(sorted(mapped_leaves)),
            "draft_gene_ids": ";".join(sorted(draft_genes)), "draft_gene_count": len(draft_genes),
            "confidence": score, "evidence": ";".join(sorted(classes)),
            "curated_flag": str(curated).lower(), "review_status": review_status,
            "simulation_active_recommendation": simulation,
            "manual_lipid_override": str(manual_override).lower(), "source_candidate_rows": len(rows),
            "notes": notes + f" Supplemental full-KO mapped genes={len(supplemental_genes)}.",
        })

    write_tsv(args.output, outputs)
    model_summary: dict[str, dict[str, object]] = {}
    for model in sorted({row["template_model"] for row in outputs}):
        subset = [row for row in outputs if row["template_model"] == model]
        with_gpr = [row for row in subset if row["draft_gpr"]]
        model_summary[model] = {
            "template_reactions": len(subset),
            "reactions_with_draft_GPR": len(with_gpr),
            "draft_GPR_coverage_fraction": len(with_gpr) / len(subset),
            "unique_draft_genes": len({gene for row in with_gpr for gene in split_ids(str(row["draft_gene_ids"]))}),
            "complete_or_manual_GPR": sum(row["gpr_completeness"] in {"complete_GPR", "manual_lipid_complete"} for row in subset),
            "incomplete_GPR": sum(row["gpr_completeness"] == "incomplete_GPR" for row in subset),
        }

    summary = {
        "scope": "conventional high-recall draft GPR mapping across iVS1191, iCS1079 and iCY1170_DHA templates",
        "source_candidate_rows": len(candidate_rows),
        "source_candidate_unique_genes": len({row["hx_gene_id"] for row in candidate_rows}),
        "full_KO_evidence_pairs": len(full_ko_rows),
        "full_KO_unique_genes": len({row["gene_id"] for row in full_ko_rows}),
        "full_KO_Kegg_mapping_rows": len(full_kegg_rows),
        "template_reactions": len(outputs),
        "reactions_with_draft_GPR": len(reactions_with_draft),
        "draft_GPR_coverage_fraction": len(reactions_with_draft) / len(outputs),
        "reaction_clusters": len({row["reaction_cluster_id"] for row in outputs}),
        "reaction_clusters_with_draft_GPR": len({row["reaction_cluster_id"] for row in outputs if row["draft_gpr"]}),
        "reaction_cluster_draft_GPR_coverage_fraction": (
            len({row["reaction_cluster_id"] for row in outputs if row["draft_gpr"]})
            / len({row["reaction_cluster_id"] for row in outputs})
        ),
        "unique_HX_genes_in_draft_GPRs": len(all_draft_genes),
        "gpr_completeness_counts": dict(sorted(counts.items())),
        "confidence_counts": {str(key): value for key, value in sorted(confidence_counts.items())},
        "manual_lipid_overrides_applied": sum(row["manual_lipid_override"] == "true" for row in outputs),
        "simulation_active_recommended": sum(str(row["simulation_active_recommendation"]).startswith("active") for row in outputs),
        "per_model": model_summary,
        "policy": {
            "draft_admission": "confidence 2 sequence annotation is sufficient; KO/EC/RBH/annotation mappings are retained without requiring evidence convergence",
            "isoenzymes": "all reasonable candidates for a mapped template leaf are OR alternatives",
            "complexes": "original AND branch is emitted only when every leaf maps; missing leaf yields incomplete_GPR and inactive simulation recommendation",
            "multifunctional_genes": "one HX parent gene may map to multiple reactions when annotation supports those functions",
            "curated_flag": "evidence convergence remains a review/curation attribute, not a Stage-1 draft gate",
            "lipid": "114 accepted manual lipid rules override iVS template mapping",
            "confidence_scale": {
                "0": "no mapped gene evidence",
                "1": "reserved for weak unresolved mapping",
                "2": "single sequence-annotation or orthology route; admissible Stage-1 draft",
                "3": "strong single route or multiple routes on a complete draft rule",
                "4": "convergent strong evidence on a complete draft rule, or accepted manual lipid override",
            },
        },
        "input_hashes": {
            "candidate_ledger": sha256(args.candidate_ledger), "template_ledger": sha256(args.template_ledger),
            "full_KO": sha256(args.full_ko), "full_KO_Kegg_mapping": sha256(args.full_kegg),
            "lipid_overrides": sha256(args.lipid_overrides),
        },
        "output": str(args.output.relative_to(ROOT)),
    }
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.report_dir / "README.md").write_text(
        "# Conventional high-recall HX-308 template GPR ledger\n\n"
        f"The ledger covers **{len(outputs):,} template reactions** from three models and assigns draft GPRs to "
        f"**{len(reactions_with_draft):,} reaction records** using **{len(all_draft_genes):,} HX genes**. "
        "Confidence 2 sequence annotation is sufficient for a Stage-1 draft; evidence convergence is retained as "
        "`curated_flag`, not an admission gate.\n\n"
        f"There are **{counts['incomplete_GPR']:,} incomplete complex GPRs**. These retain mapped and missing leaves "
        "but are recommended inactive for simulation. All complete original OR branches are retained; reasonable "
        "candidates for the same leaf become OR alternatives.\n\n"
        f"All **{sum(row['manual_lipid_override'] == 'true' for row in outputs)} iVS lipid rules** use the independent "
        "manual adjudication and override the template mapping.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
