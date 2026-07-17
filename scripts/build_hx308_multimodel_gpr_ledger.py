#!/usr/bin/env python3
"""Build a conservative three-model reaction/GPR candidate ledger for HX-308.

The output is deliberately non-importable as an accepted model. Reference
Boolean rules, biochemical crosswalks, and HX candidate genes occupy separate
columns so that shared KO/EC evidence cannot silently invent a complex.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.multimodel import (  # noqa: E402
    ModelAudit,
    ReactionTemplate,
    crosswalk_reaction_clusters,
    lipid_categories,
    parse_sbml_templates,
)
from gsmm.gpr.aurli1_orthology import expand_aurli1_candidate_expression  # noqa: E402
from gsmm.gpr.template_mapping import (  # noqa: E402
    expand_template_gpr_candidate,
    hx_candidates_for_template_gene,
    read_hx_ko_consensus,
    read_template_gene_workbook,
)


MODEL_SPECS = (
    ("iVS1191", "iVS1191.xml"),
    ("iCS1079", "iCS1079.xml"),
    ("iCY1170_DHA", "iCY1170_DHA.xml"),
)

REACTION_LEDGER_FIELDS = (
    "reaction_cluster_id", "crosswalk_bases", "cluster_models", "cluster_gpr_conflict",
    "template_model", "template_reaction_id", "template_reaction_name", "reversible",
    "compartments", "kegg_reaction_ids", "ec_numbers", "metanetx_reaction_ids",
    "bigg_reaction_ids", "biocyc_reaction_ids", "chemistry_signature",
    "template_gpr", "template_boolean_profile", "template_gene_count",
    "template_expanded_hx_candidate_expression", "mapped_template_leaf_count",
    "unresolved_template_leaf_count", "rbh_template_leaf_count",
    "one_way_template_leaf_count", "ambiguous_template_leaf_count",
    "unmapped_template_leaf_count", "direct_hx_candidate_genes",
    "direct_candidate_bases", "manual_lipid_candidate_rule", "lipid_categories",
    "acceptance_state", "logic_safety_note",
)

CANDIDATE_LEDGER_FIELDS = (
    "reaction_cluster_id", "template_model", "template_reaction_id", "template_reaction_name",
    "lipid_categories", "template_gpr", "template_boolean_profile", "template_leaf_id",
    "template_leaf_ko_ids", "hx_gene_id", "hx_gene_model_alias", "hx_ko_id",
    "mapping_basis", "evidence_priority", "evidence_status", "orthology_classification",
    "orthology_quality_tier", "orthology_pident", "orthology_bitscore",
    "orthology_aurli1_coverage", "orthology_hx_coverage", "near_best_rank",
    "swissprot_accession", "swissprot_title",
    "swissprot_evidence_class", "lipid_priority", "lipid_gene_model_classification",
    "acceptance_state", "required_adjudication",
)

CROSSWALK_FIELDS = (
    "reaction_cluster_id", "models", "member_count", "members", "crosswalk_bases",
    "boolean_profiles", "gpr_conflict", "lipid_categories", "ec_only_additional_models",
    "acceptance_state",
)

MODEL_AUDIT_FIELDS = (
    "model_id", "species", "species_without_id", "reactions",
    "declared_gene_products_or_note_tokens", "unique_gpr_gene_tokens", "reactions_with_gpr",
    "reactions_with_and", "reactions_with_or", "reactions_with_kegg", "reactions_with_ec",
    "reactions_with_metanetx",
)

LIPID_COVERAGE_FIELDS = (
    "lipid_category", "template_reactions", "models_and_reaction_counts", "reactions_with_gpr",
    "reactions_with_any_hx_candidate", "reactions_with_any_rbh_candidate",
    "orthology_leaf_classification_counts", "boolean_profile_counts", "reaction_clusters",
    "clusters_with_boolean_profile_conflict", "clusters_with_gpr_presence_conflict",
    "interpretation",
)


def split_values(value: str) -> list[str]:
    return [item for item in re.split(r"[;,]", value) if item]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_swissprot(path: Path) -> dict[str, dict[str, str]]:
    return {row["gene_id"]: row for row in read_tsv(path)}


def read_priority(path: Path) -> dict[str, dict[str, str]]:
    return {row["gene_id"]: row for row in read_tsv(path)}


def read_lipid_audit(path: Path) -> dict[str, dict[str, str]]:
    return {row["gene_id"]: row for row in read_tsv(path)}


def read_aurli1_orthology(
    mapping_path: Path,
    near_best_path: Path,
) -> tuple[dict[str, dict[str, str]], dict[str, list[dict[str, str]]]]:
    mappings = {row["aurli1_gene_id"]: row for row in read_tsv(mapping_path)}
    near: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(near_best_path):
        near[row["aurli1_gene_id"]].append(row)
    for rows in near.values():
        rows.sort(key=lambda row: int(row["near_best_rank"]))
    return mappings, dict(near)


def mapping_priority(mapping_basis: str, quality: str = "") -> str:
    if mapping_basis == "manual_lipid_gene_model_audit_candidate":
        return "1_targeted_lipid_gene_model_candidate"
    if mapping_basis == "Aurli1_direct_RBH_candidate":
        return "1_direct_high_coverage_RBH_candidate" if quality == "high_coverage" else "2_partial_RBH_candidate"
    if mapping_basis == "Aurli1_one_way_best_hit_candidate":
        return "3_one_way_orthology_candidate"
    if mapping_basis == "Aurli1_near_best_paralog_candidate":
        return "4_ambiguous_near_best_paralog_candidate"
    if mapping_basis == "iVS1191_leaf_shared_KO_candidate":
        return "5_reference_leaf_shared_KO_candidate"
    if mapping_basis.startswith("HX_KO_to_KEGG_reaction"):
        return "6_reaction_level_KEGG_candidate"
    return "7_reaction_level_EC_candidate"


def read_hx_reaction_indexes(
    path: Path,
    consensus_rows: list[dict[str, str]],
) -> tuple[dict[str, list[dict[str, str]]], dict[str, list[dict[str, str]]]]:
    evidence = {
        (row["gene_id"], row["ko_id"]): row
        for row in consensus_rows
        if row.get("excluded_from_metabolic_gpr", "false").lower() != "true"
    }
    by_reaction: dict[str, dict[tuple[str, str], dict[str, str]]] = defaultdict(dict)
    by_ec: dict[str, dict[tuple[str, str], dict[str, str]]] = defaultdict(dict)
    for row in read_tsv(path):
        gene_id, ko_id = row["gene_id"], row["ko_id"]
        consensus = evidence.get((gene_id, ko_id), {})
        candidate = {
            "hx_gene_id": gene_id,
            "hx_ko_id": ko_id,
            "evidence_status": consensus.get("evidence_status", "unknown"),
            "ko_sources": consensus.get("sources", row.get("ko_source", "")),
        }
        for reaction_id in split_values(row.get("reaction_ids", "")):
            by_reaction[reaction_id][(gene_id, ko_id)] = candidate
        for ec_number in split_values(row.get("ec_numbers", "")):
            by_ec[ec_number][(gene_id, ko_id)] = candidate
    return (
        {key: sorted(values.values(), key=lambda row: (row["hx_gene_id"], row["hx_ko_id"])) for key, values in by_reaction.items()},
        {key: sorted(values.values(), key=lambda row: (row["hx_gene_id"], row["hx_ko_id"])) for key, values in by_ec.items()},
    )


def model_statistics(audit: ModelAudit) -> dict[str, object]:
    reactions = audit.reactions
    unique_genes = {gene for reaction in reactions for gene in reaction.genes}
    return {
        "model_id": audit.model_id,
        "species": audit.species_count,
        "species_without_id": audit.species_without_id,
        "reactions": len(reactions),
        "declared_gene_products_or_note_tokens": audit.declared_gene_products,
        "unique_gpr_gene_tokens": len(unique_genes),
        "reactions_with_gpr": sum(bool(reaction.gpr) for reaction in reactions),
        "reactions_with_and": sum("and_only" in reaction.boolean_profile or "mixed" in reaction.boolean_profile for reaction in reactions),
        "reactions_with_or": sum("or_only" in reaction.boolean_profile or "mixed" in reaction.boolean_profile for reaction in reactions),
        "reactions_with_kegg": sum(bool(reaction.kegg_reactions) for reaction in reactions),
        "reactions_with_ec": sum(bool(reaction.ec_numbers) for reaction in reactions),
        "reactions_with_metanetx": sum(bool(reaction.metanetx_reactions) for reaction in reactions),
    }


def libsbml_error_audit(path: Path) -> dict[str, object]:
    import libsbml

    document = libsbml.readSBML(str(path))
    errors = [document.getError(index) for index in range(document.getNumErrors())]
    return {
        "libsbml_version": libsbml.getLibSBMLDottedVersion(),
        "diagnostics_total": len(errors),
        "error_or_fatal_count": sum(error.getSeverity() >= libsbml.LIBSBML_SEV_ERROR for error in errors),
        "messages": sorted({error.getMessage().strip() for error in errors if error.getSeverity() >= libsbml.LIBSBML_SEV_ERROR}),
    }


def icy_conversion_audit(
    official: ModelAudit,
    converted: ModelAudit,
    official_path: Path,
    converted_path: Path,
) -> dict[str, object]:
    official_by_id = {reaction.reaction_id: reaction for reaction in official.reactions}
    converted_by_id = {reaction.reaction_id: reaction for reaction in converted.reactions}
    common = sorted(set(official_by_id) & set(converted_by_id))
    return {
        "official_reactions": len(official.reactions),
        "converted_reactions": len(converted.reactions),
        "common_normalized_reaction_ids": len(common),
        "same_gene_leaf_sets": sum(
            official_by_id[identifier].genes == converted_by_id[identifier].genes for identifier in common
        ),
        "same_boolean_profiles": sum(
            official_by_id[identifier].boolean_profile == converted_by_id[identifier].boolean_profile
            for identifier in common
        ),
        "same_exact_chemistry_signature": sum(
            official_by_id[identifier].chemistry_signature == converted_by_id[identifier].chemistry_signature
            for identifier in common
        ),
        "official_libsbml_validation": libsbml_error_audit(official_path),
        "converted_libsbml_validation": libsbml_error_audit(converted_path),
        "usage_decision": (
            "The official Level-2 file is the provenance-authoritative template but is invalid SBML "
            "because three species and three speciesReferences lack required IDs. The author-distributed "
            "Level-3 conversion validates in libSBML, but remains comparison-only here; neither file is "
            "silently repaired during candidate mapping."
        ),
    }


def lipid_manual_candidates(
    reaction: ReactionTemplate,
    audit: dict[str, dict[str, str]],
) -> tuple[list[tuple[str, str]], str]:
    categories = set(lipid_categories(reaction))
    text = f"{reaction.reaction_id} {reaction.reaction_name}".lower()
    candidates: list[tuple[str, str]] = []
    rule = ""
    if "PUFA_synthase" in categories:
        candidates.extend((gene, audit[gene].get("candidate_id", "-")) for gene in ("A1592", "A1593", "A1117"))
        rule = "A1592 and A1593 and A1117"
    if "delta 5" in text or "d5des" in text:
        candidates.append(("A5946", audit["A5946"].get("candidate_id", "-")))
        rule = "A5946_delta5DES_split_candidate"
    if "FAS" in categories and "acetyl-coa carboxylase" not in text and "PUFA_synthase" not in categories:
        candidates.append(("A3492", audit["A3492"].get("candidate_id", "-")))
        rule = "A3492"
    return candidates, rule


def candidate_row(
    reaction: ReactionTemplate,
    cluster_id: str,
    categories: str,
    gene_id: str,
    *,
    mapping_basis: str,
    template_leaf: str = "",
    template_leaf_kos: str = "",
    ko_id: str = "",
    evidence_status: str = "",
    gene_alias: str = "",
    swissprot: dict[str, dict[str, str]],
    priority: dict[str, dict[str, str]],
    lipid_audit: dict[str, dict[str, str]],
    orthology: dict[str, str] | None = None,
    near_best_rank: str = "",
) -> dict[str, object]:
    swiss = swissprot.get(gene_id, {})
    audit = lipid_audit.get(gene_id, {})
    orthology = orthology or {}
    return {
        "reaction_cluster_id": cluster_id,
        "template_model": reaction.model_id,
        "template_reaction_id": reaction.reaction_id,
        "template_reaction_name": reaction.reaction_name,
        "lipid_categories": categories,
        "template_gpr": reaction.gpr,
        "template_boolean_profile": reaction.boolean_profile,
        "template_leaf_id": template_leaf,
        "template_leaf_ko_ids": template_leaf_kos,
        "hx_gene_id": gene_id,
        "hx_gene_model_alias": gene_alias if gene_alias and gene_alias != "-" else gene_id,
        "hx_ko_id": ko_id,
        "mapping_basis": mapping_basis,
        "evidence_priority": mapping_priority(mapping_basis, orthology.get("quality_tier", "")),
        "evidence_status": evidence_status,
        "orthology_classification": orthology.get("classification", ""),
        "orthology_quality_tier": orthology.get("quality_tier", ""),
        "orthology_pident": orthology.get("pident", ""),
        "orthology_bitscore": orthology.get("bitscore", ""),
        "orthology_aurli1_coverage": orthology.get("aurli1_coverage", ""),
        "orthology_hx_coverage": orthology.get("hx_coverage", ""),
        "near_best_rank": near_best_rank,
        "swissprot_accession": swiss.get("swissprot_accession", ""),
        "swissprot_title": swiss.get("swissprot_title", ""),
        "swissprot_evidence_class": swiss.get("evidence_class", ""),
        "lipid_priority": str(gene_id in priority).lower(),
        "lipid_gene_model_classification": audit.get("classification", ""),
        "acceptance_state": "candidate_only_not_an_accepted_hx_gpr",
        "required_adjudication": (
            "sequence/domain and localization and exact reaction chemistry and paralog/complex logic"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model-dir", type=Path,
        default=ROOT / "data/external/hx308/reference_models/models",
    )
    parser.add_argument(
        "--icy-l3", type=Path,
        default=ROOT / "data/external/hx308/reference_models/models/iCY1170_DHA_biorxiv_L3.xml",
    )
    parser.add_argument(
        "--gene-workbook", type=Path,
        default=ROOT / "data/external/hx308/reference_models/sources/ivs1191_biorxiv_2020-11-08/SuppInfo_Gene_reannotation.xlsx",
    )
    parser.add_argument(
        "--hx-ko-consensus", type=Path,
        default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_consensus.tsv",
    )
    parser.add_argument(
        "--hx-kegg-mapping", type=Path,
        default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_kegg_mapping.tsv",
    )
    parser.add_argument(
        "--swissprot", type=Path,
        default=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv",
    )
    parser.add_argument(
        "--lipid-priority", type=Path,
        default=ROOT / "config/hx308_lipid_priority_genes.tsv",
    )
    parser.add_argument(
        "--lipid-gene-audit", type=Path,
        default=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv",
    )
    parser.add_argument(
        "--aurli1-orthology", type=Path,
        default=ROOT / "data/processed/hx308/gpr/aurli1_orthology/aurli1_to_hx308_orthology.tsv",
    )
    parser.add_argument(
        "--aurli1-near-best", type=Path,
        default=ROOT / "data/processed/hx308/gpr/aurli1_orthology/aurli1_near_best_hx_candidates.tsv",
    )
    parser.add_argument(
        "--output-dir", type=Path,
        default=ROOT / "data/processed/hx308/gpr/multimodel",
    )
    parser.add_argument(
        "--report-dir", type=Path,
        default=ROOT / "reports/hx308-gpr/multimodel",
    )
    args = parser.parse_args()

    audits = [
        parse_sbml_templates(args.model_dir / filename, model_id)
        for model_id, filename in MODEL_SPECS
    ]
    icy_converted = parse_sbml_templates(args.icy_l3, "iCY1170_DHA_L3_comparison")
    reactions = [reaction for audit in audits for reaction in audit.reactions]
    reaction_by_key = {reaction.key: reaction for reaction in reactions}
    cluster_for_reaction, cluster_summaries = crosswalk_reaction_clusters(reactions)

    consensus_rows = read_tsv(args.hx_ko_consensus)
    hx_by_ko, _ = read_hx_ko_consensus(args.hx_ko_consensus)
    hx_by_kegg, hx_by_ec = read_hx_reaction_indexes(args.hx_kegg_mapping, consensus_rows)
    template_records = read_template_gene_workbook(args.gene_workbook)
    swissprot = read_swissprot(args.swissprot)
    priority = read_priority(args.lipid_priority)
    lipid_audit = read_lipid_audit(args.lipid_gene_audit)
    aurli1_orthology, aurli1_near_best = read_aurli1_orthology(
        args.aurli1_orthology, args.aurli1_near_best
    )

    reaction_rows: list[dict[str, object]] = []
    candidate_rows: list[dict[str, object]] = []
    reaction_candidate_genes: dict[tuple[str, str], set[str]] = defaultdict(set)
    reaction_candidate_bases: dict[tuple[str, str], set[str]] = defaultdict(set)
    reaction_rbh_genes: dict[tuple[str, str], set[str]] = defaultdict(set)

    for reaction in reactions:
        cluster_id = cluster_for_reaction[reaction.key]
        cluster = cluster_summaries[cluster_id]
        categories_tuple = lipid_categories(reaction)
        categories = ";".join(categories_tuple)
        candidates_by_leaf: dict[str, list[dict[str, str]]] = {}
        mapped_leaves: set[str] = set()
        leaf_classification_counts: Counter[str] = Counter()

        if reaction.model_id == "iVS1191":
            for leaf in reaction.genes:
                leaf_candidates = hx_candidates_for_template_gene(leaf, template_records, hx_by_ko)
                candidates_by_leaf[leaf] = leaf_candidates
                if leaf_candidates:
                    mapped_leaves.add(leaf)
                leaf_kos = ";".join(sorted({row["template_ko_id"] for row in leaf_candidates}))
                for candidate in leaf_candidates:
                    gene_id = candidate["hx_gene_id"]
                    candidate_rows.append(candidate_row(
                        reaction, cluster_id, categories, gene_id,
                        mapping_basis="iVS1191_leaf_shared_KO_candidate",
                        template_leaf=leaf,
                        template_leaf_kos=leaf_kos,
                        ko_id=candidate["hx_ko_id"],
                        evidence_status=candidate["hx_ko_evidence_status"],
                        swissprot=swissprot, priority=priority, lipid_audit=lipid_audit,
                    ))
                    reaction_candidate_genes[reaction.key].add(gene_id)
                    reaction_candidate_bases[reaction.key].add("iVS1191_leaf_shared_KO")

        if reaction.model_id in {"iCS1079", "iCY1170_DHA"}:
            for leaf in reaction.genes:
                orthology = aurli1_orthology.get(leaf, {"classification": "unmapped"})
                classification = orthology.get("classification", "unmapped")
                leaf_classification_counts[classification] += 1
                if classification != "unmapped":
                    mapped_leaves.add(leaf)
                if classification in {"rbh", "one_way"} and orthology.get("best_hx_gene_id"):
                    orthology_candidates = [{
                        "hx_gene_id": orthology["best_hx_gene_id"],
                        "near_best_rank": "1",
                        **orthology,
                    }]
                elif classification == "ambiguous":
                    orthology_candidates = [
                        {**orthology, **candidate}
                        for candidate in aurli1_near_best.get(leaf, [])
                    ]
                else:
                    orthology_candidates = []
                candidates_by_leaf[leaf] = [
                    {"hx_gene_id": candidate["hx_gene_id"]} for candidate in orthology_candidates
                ]
                basis = {
                    "rbh": "Aurli1_direct_RBH_candidate",
                    "one_way": "Aurli1_one_way_best_hit_candidate",
                    "ambiguous": "Aurli1_near_best_paralog_candidate",
                }.get(classification, "")
                for candidate in orthology_candidates:
                    gene_id = candidate["hx_gene_id"]
                    candidate_rows.append(candidate_row(
                        reaction, cluster_id, categories, gene_id,
                        mapping_basis=basis,
                        template_leaf=leaf,
                        evidence_status=candidate.get("quality_tier", ""),
                        orthology={**orthology, **candidate},
                        near_best_rank=candidate.get("near_best_rank", ""),
                        swissprot=swissprot, priority=priority, lipid_audit=lipid_audit,
                    ))
                    reaction_candidate_genes[reaction.key].add(gene_id)
                    reaction_candidate_bases[reaction.key].add(basis.removesuffix("_candidate"))
                    if classification == "rbh":
                        reaction_rbh_genes[reaction.key].add(gene_id)

        for kegg_id in reaction.kegg_reactions:
            for candidate in hx_by_kegg.get(kegg_id, []):
                gene_id = candidate["hx_gene_id"]
                candidate_rows.append(candidate_row(
                    reaction, cluster_id, categories, gene_id,
                    mapping_basis=f"HX_KO_to_KEGG_reaction:{kegg_id}",
                    ko_id=candidate["hx_ko_id"], evidence_status=candidate["evidence_status"],
                    swissprot=swissprot, priority=priority, lipid_audit=lipid_audit,
                ))
                reaction_candidate_genes[reaction.key].add(gene_id)
                reaction_candidate_bases[reaction.key].add("HX_KO_to_KEGG_reaction")

        for ec_number in reaction.ec_numbers:
            for candidate in hx_by_ec.get(ec_number, []):
                gene_id = candidate["hx_gene_id"]
                candidate_rows.append(candidate_row(
                    reaction, cluster_id, categories, gene_id,
                    mapping_basis=f"HX_KO_to_EC_candidate:{ec_number}",
                    ko_id=candidate["hx_ko_id"], evidence_status=candidate["evidence_status"],
                    swissprot=swissprot, priority=priority, lipid_audit=lipid_audit,
                ))
                reaction_candidate_genes[reaction.key].add(gene_id)
                reaction_candidate_bases[reaction.key].add("HX_KO_to_EC_candidate")

        manual_candidates, manual_rule = lipid_manual_candidates(reaction, lipid_audit)
        for gene_id, alias in manual_candidates:
            candidate_rows.append(candidate_row(
                reaction, cluster_id, categories, gene_id,
                mapping_basis="manual_lipid_gene_model_audit_candidate",
                evidence_status=lipid_audit[gene_id]["classification"], gene_alias=alias,
                swissprot=swissprot, priority=priority, lipid_audit=lipid_audit,
            ))
            reaction_candidate_genes[reaction.key].add(gene_id)
            reaction_candidate_bases[reaction.key].add("manual_lipid_gene_model_audit")

        if reaction.gpr:
            if reaction.model_id == "iVS1191":
                expanded = expand_template_gpr_candidate(reaction.gpr, reaction.genes, candidates_by_leaf)
            else:
                expanded = expand_aurli1_candidate_expression(
                    reaction.gpr, reaction.genes, aurli1_orthology
                )
        else:
            expanded = ""
        reaction_rows.append({
            "reaction_cluster_id": cluster_id,
            "crosswalk_bases": ";".join(cluster["crosswalk_bases"]),
            "cluster_models": ";".join(cluster["models"]),
            "cluster_gpr_conflict": cluster["gpr_conflict"],
            "template_model": reaction.model_id,
            "template_reaction_id": reaction.reaction_id,
            "template_reaction_name": reaction.reaction_name,
            "reversible": str(reaction.reversible).lower(),
            "compartments": ";".join(reaction.compartments),
            "kegg_reaction_ids": ";".join(reaction.kegg_reactions),
            "ec_numbers": ";".join(reaction.ec_numbers),
            "metanetx_reaction_ids": ";".join(reaction.metanetx_reactions),
            "bigg_reaction_ids": ";".join(reaction.bigg_reactions),
            "biocyc_reaction_ids": ";".join(reaction.biocyc_reactions),
            "chemistry_signature": reaction.chemistry_signature,
            "template_gpr": reaction.gpr,
            "template_boolean_profile": reaction.boolean_profile,
            "template_gene_count": len(reaction.genes),
            "template_expanded_hx_candidate_expression": expanded,
            "mapped_template_leaf_count": len(mapped_leaves),
            "unresolved_template_leaf_count": len(reaction.genes) - len(mapped_leaves),
            "rbh_template_leaf_count": leaf_classification_counts["rbh"],
            "one_way_template_leaf_count": leaf_classification_counts["one_way"],
            "ambiguous_template_leaf_count": leaf_classification_counts["ambiguous"],
            "unmapped_template_leaf_count": leaf_classification_counts["unmapped"],
            "direct_hx_candidate_genes": ";".join(sorted(reaction_candidate_genes[reaction.key])),
            "direct_candidate_bases": ";".join(sorted(reaction_candidate_bases[reaction.key])),
            "manual_lipid_candidate_rule": manual_rule,
            "lipid_categories": categories,
            "acceptance_state": "candidate_only_not_an_accepted_hx_gpr",
            "logic_safety_note": (
                "Reference Boolean retained; KO/EC candidates are not substituted as final AND/OR logic."
            ),
        })

    # De-duplicate identical candidate evidence rows without collapsing distinct bases.
    deduplicated: dict[tuple[object, ...], dict[str, object]] = {}
    key_fields = (
        "reaction_cluster_id", "template_model", "template_reaction_id", "template_leaf_id",
        "hx_gene_id", "hx_ko_id", "mapping_basis",
    )
    for row in candidate_rows:
        deduplicated[tuple(row[field] for field in key_fields)] = row
    candidate_rows = sorted(
        deduplicated.values(),
        key=lambda row: (
            row["reaction_cluster_id"], row["template_model"], row["template_reaction_id"],
            row["evidence_priority"], row["hx_gene_id"], row["mapping_basis"],
        ),
    )

    ec_to_models: dict[str, set[str]] = defaultdict(set)
    for reaction in reactions:
        for ec_number in reaction.ec_numbers:
            ec_to_models[ec_number].add(reaction.model_id)

    crosswalk_rows: list[dict[str, object]] = []
    lipid_conflict_rows: list[dict[str, object]] = []
    for cluster_id, cluster in sorted(cluster_summaries.items()):
        members = [reaction_by_key[tuple(member)] for member in cluster["members"]]
        categories = sorted({category for reaction in members for category in lipid_categories(reaction)})
        member_ec = {ec for reaction in members for ec in reaction.ec_numbers}
        ec_models = sorted({model for ec in member_ec for model in ec_to_models[ec]} - set(cluster["models"]))
        row = {
            "reaction_cluster_id": cluster_id,
            "models": ";".join(cluster["models"]),
            "member_count": len(members),
            "members": ";".join(f"{reaction.model_id}:{reaction.reaction_id}" for reaction in members),
            "crosswalk_bases": ";".join(cluster["crosswalk_bases"]),
            "boolean_profiles": ";".join(cluster["boolean_profiles"]),
            "gpr_conflict": cluster["gpr_conflict"],
            "lipid_categories": ";".join(categories),
            "ec_only_additional_models": ";".join(ec_models),
            "acceptance_state": "crosswalk_candidate_not_reaction_identity_acceptance",
        }
        crosswalk_rows.append(row)
        if categories:
            hx_genes = sorted({gene for reaction in members for gene in reaction_candidate_genes[reaction.key]})
            notes: list[str] = []
            if "PUFA_synthase" in categories:
                notes.append(
                    "iVS1191 encodes PfaA AND PfaB AND PfaC AND PPTase on PUFA steps; HX audit treats "
                    "A4585/PPTase as activation dependency, not automatically as a fourth product-level AND leaf."
                )
            if "DES" in categories and any("delta 5" in reaction.reaction_name.lower() for reaction in members):
                notes.append("A5946 requires the provisional 439-aa split model; the supplier 1923-aa fusion is unsafe for enzyme constraints.")
            lipid_conflict_rows.append({
                **row,
                "hx_candidate_genes": ";".join(hx_genes),
                "manual_review_note": " ".join(notes),
            })

    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output_dir / "reaction_template_ledger.tsv", REACTION_LEDGER_FIELDS, reaction_rows)
    write_tsv(args.output_dir / "reaction_gpr_candidate_ledger.tsv", CANDIDATE_LEDGER_FIELDS, candidate_rows)
    write_tsv(args.output_dir / "reaction_crosswalk_clusters.tsv", CROSSWALK_FIELDS, crosswalk_rows)
    write_tsv(
        args.report_dir / "lipid_template_conflicts.tsv",
        CROSSWALK_FIELDS + ("hx_candidate_genes", "manual_review_note"),
        lipid_conflict_rows,
    )

    model_stats = [model_statistics(audit) for audit in audits]
    write_tsv(args.report_dir / "model_gpr_audit.tsv", MODEL_AUDIT_FIELDS, model_stats)
    lipid_coverage_rows: list[dict[str, object]] = []
    for category in ("PUFA_synthase", "FAS", "ELO", "DES", "TAG", "PL", "lipolysis", "beta_oxidation"):
        category_reactions = [reaction for reaction in reactions if category in lipid_categories(reaction)]
        category_clusters = {cluster_for_reaction[reaction.key] for reaction in category_reactions}
        conflict_counts = Counter(cluster_summaries[cluster_id]["gpr_conflict"] for cluster_id in category_clusters)
        interpretation = {
            "PUFA_synthase": "Preserve model rules, but adjudicate PfaA/PfaB/PfaC separately from PPTase activation dependency.",
            "FAS": "A3492 is a single-chain multifunctional FAS candidate; acetyl-CoA carboxylase remains a separate enzyme.",
            "ELO": "EC/family matches do not establish acyl-chain length or double-bond substrate specificity.",
            "DES": "Regioselectivity and substrate class require phylogeny, motifs, topology and gene-model review.",
            "TAG": "DGAT/PDAT/lipase paralogs require reaction-class and compartment adjudication.",
            "PL": "Broad phospholipid enzyme families cannot be reduced to shared EC or KO alone.",
            "lipolysis": "Low direct mapping coverage reflects nonspecific lipase names and incomplete orthology, not pathway absence.",
            "beta_oxidation": "High candidate coverage contains many paralogs; peroxisomal versus mitochondrial logic remains unresolved.",
        }[category]
        lipid_coverage_rows.append({
            "lipid_category": category,
            "template_reactions": len(category_reactions),
            "models_and_reaction_counts": ";".join(
                f"{model}:{count}" for model, count in sorted(Counter(r.model_id for r in category_reactions).items())
            ),
            "reactions_with_gpr": sum(bool(reaction.gpr) for reaction in category_reactions),
            "reactions_with_any_hx_candidate": sum(
                bool(reaction_candidate_genes[reaction.key]) for reaction in category_reactions
            ),
            "reactions_with_any_rbh_candidate": sum(
                bool(reaction_rbh_genes[reaction.key]) for reaction in category_reactions
            ),
            "orthology_leaf_classification_counts": ";".join(
                f"{classification}:{count}" for classification, count in sorted(Counter(
                    aurli1_orthology.get(leaf, {"classification": "not_Aurli1_model"})["classification"]
                    for reaction in category_reactions
                    if reaction.model_id in {"iCS1079", "iCY1170_DHA"}
                    for leaf in reaction.genes
                ).items())
            ),
            "boolean_profile_counts": ";".join(
                f"{profile}:{count}" for profile, count in sorted(
                    Counter(reaction.boolean_profile.split(":", 1)[0] for reaction in category_reactions).items()
                )
            ),
            "reaction_clusters": len(category_clusters),
            "clusters_with_boolean_profile_conflict": conflict_counts["boolean_profile_conflict"],
            "clusters_with_gpr_presence_conflict": conflict_counts["gpr_presence_conflict"],
            "interpretation": interpretation,
        })
    write_tsv(args.report_dir / "lipid_template_coverage.tsv", LIPID_COVERAGE_FIELDS, lipid_coverage_rows)
    all_genes = {row["hx_gene_id"] for row in candidate_rows}
    all_clusters = set(cluster_summaries)
    multi_model_clusters = {
        cluster_id for cluster_id, cluster in cluster_summaries.items() if len(cluster["models"]) > 1
    }
    lipid_category_counts = Counter(
        category for reaction in reactions for category in lipid_categories(reaction)
    )
    lipid_conflict_counts = Counter(row["gpr_conflict"] for row in lipid_conflict_rows)
    summary = {
        "scope": "iVS1191+iCS1079+iCY1170_DHA full-network candidate integration",
        "model_audits": model_stats,
        "icy_level2_vs_level3_audit": icy_conversion_audit(
            audits[2], icy_converted, args.model_dir / "iCY1170_DHA.xml", args.icy_l3
        ),
        "template_reactions_total": len(reactions),
        "reaction_clusters_total": len(all_clusters),
        "multi_model_reaction_clusters": len(multi_model_clusters),
        "three_model_reaction_clusters": sum(
            len(cluster["models"]) == 3 for cluster in cluster_summaries.values()
        ),
        "crosswalk_basis_counts": dict(sorted(Counter(
            basis for cluster in cluster_summaries.values() for basis in cluster["crosswalk_bases"]
        ).items())),
        "candidate_ledger_rows": len(candidate_rows),
        "unique_hx_candidate_genes": len(all_genes),
        "template_reactions_with_any_hx_candidate": sum(bool(reaction_candidate_genes[reaction.key]) for reaction in reactions),
        "template_reactions_with_any_direct_rbh_candidate": sum(bool(reaction_rbh_genes[reaction.key]) for reaction in reactions),
        "aurli1_model_leaf_orthology_classification_counts": dict(sorted(Counter(
            aurli1_orthology.get(leaf, {"classification": "unmapped"})["classification"]
            for reaction in reactions if reaction.model_id in {"iCS1079", "iCY1170_DHA"}
            for leaf in reaction.genes
        ).items())),
        "accepted_hx_gprs": 0,
        "lipid_template_reaction_counts": dict(sorted(lipid_category_counts.items())),
        "lipid_cluster_conflict_counts": dict(sorted(lipid_conflict_counts.items())),
        "safety_invariant": (
            "Shared KO/EC evidence yields candidate genes only. It never creates a final complex AND, "
            "isoenzyme OR, compartment assignment, or accepted reaction identity."
        ),
        "outputs": {
            "reaction_template_ledger": str((args.output_dir / "reaction_template_ledger.tsv").relative_to(ROOT)),
            "candidate_ledger": str((args.output_dir / "reaction_gpr_candidate_ledger.tsv").relative_to(ROOT)),
            "crosswalk_clusters": str((args.output_dir / "reaction_crosswalk_clusters.tsv").relative_to(ROOT)),
            "lipid_conflicts": str((args.report_dir / "lipid_template_conflicts.tsv").relative_to(ROOT)),
            "model_gpr_audit": str((args.report_dir / "model_gpr_audit.tsv").relative_to(ROOT)),
            "lipid_template_coverage": str((args.report_dir / "lipid_template_coverage.tsv").relative_to(ROOT)),
        },
        "input_hashes": {
            **{model_id: sha256(args.model_dir / filename) for model_id, filename in MODEL_SPECS},
            "aurli1_orthology": sha256(args.aurli1_orthology),
            "aurli1_near_best": sha256(args.aurli1_near_best),
        },
    }
    summary_path = args.report_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
