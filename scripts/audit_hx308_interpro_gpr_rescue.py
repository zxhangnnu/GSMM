#!/usr/bin/env python3
"""Build the full-proteome metabolic universe and audit InterPro GPR rescue.

InterPro is an independent corroborating dimension.  It never creates an
accepted reaction, substrate, compartment or Boolean rule by itself.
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

from gsmm.annotation.interpro_rescue import (  # noqa: E402
    classify_description,
    classify_metabolic_category,
    compact_interpro_tsv,
    reaction_domain_match,
)
from gsmm.gpr.expanded_acceptance import gpr_to_dnf_branches, localization_compatible, render_dnf  # noqa: E402


DECISION_FIELDS = (
    "decision_id", "reaction_id", "proposed_gpr", "acceptance_state", "evidence_grade",
    "decision_source", "evidence_refs", "curator", "notes",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str] | tuple[str, ...] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        if not rows:
            raise ValueError(f"Explicit fields required for empty output: {path}")
        fields = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fasta_ids(path: Path) -> list[str]:
    ids = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def split_ids(value: str) -> set[str]:
    return {item for item in re.split(r"[;,|]", value or "") if item and item != "-"}


def extract_reactions(value: str) -> set[str]:
    return set(re.findall(r"\bR\d{5}\b", value or ""))


def extract_ec(value: str) -> set[str]:
    return set(re.findall(r"\b\d+\.(?:\d+|-)\.(?:\d+|-)\.(?:\d+|-)\b", value or ""))


def read_eggnog(path: Path) -> dict[str, dict[str, str]]:
    header = None
    rows: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#query"):
                header = line[1:].rstrip("\n").split("\t")
            elif line.startswith("#") or not line.strip():
                continue
            else:
                if header is None:
                    raise ValueError("eggNOG annotations lack #query header")
                values = line.rstrip("\n").split("\t")
                if len(values) != len(header):
                    raise ValueError(f"eggNOG row has {len(values)} fields; expected {len(header)}")
                rows[values[0]] = dict(zip(header, values))
    return rows


def aggregate_rows(rows: list[dict[str, str]], key: str, fields: list[str]) -> dict[str, dict[str, set[str]]]:
    result: dict[str, dict[str, set[str]]] = defaultdict(lambda: {field: set() for field in fields})
    for row in rows:
        for field in fields:
            result[row[key]][field].update(split_ids(row.get(field, "")))
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteins", type=Path, default=ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep")
    parser.add_argument("--interpro", type=Path, default=ROOT / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins.tsv")
    parser.add_argument("--interpro-summary", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/interpro109_all_proteins_summary.json")
    parser.add_argument("--gene-interpro", type=Path, default=ROOT / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv")
    parser.add_argument("--normalized", type=Path, default=ROOT / "data/interim/hx308/annotation/hx308_annotation_evidence.tsv")
    parser.add_argument("--ko", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv")
    parser.add_argument("--kegg", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv")
    parser.add_argument("--reaction-candidates", type=Path, default=ROOT / "data/processed/hx308/reaction_mapping/hx308_full_reaction_candidates.tsv")
    parser.add_argument("--transport-candidates", type=Path, default=ROOT / "data/processed/hx308/reaction_mapping/hx308_full_transport_candidates.tsv")
    parser.add_argument("--eggnog", type=Path, default=ROOT / "data/processed/hx308/annotation/eggnog_v2_1_15_ram_final/hx308.emapper.annotations")
    parser.add_argument("--swissprot", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv")
    parser.add_argument("--localization", type=Path, default=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv")
    parser.add_argument("--ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv")
    parser.add_argument("--template-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv")
    parser.add_argument("--clusters", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_crosswalk_clusters.tsv")
    parser.add_argument("--expanded", type=Path, default=ROOT / "config/hx308_stage1_expanded_gpr_decisions.tsv")
    parser.add_argument("--accepted-union", type=Path, default=ROOT / "reports/hx308-gpr/lipid-manual-adjudication/accepted_expanded_union.tsv")
    parser.add_argument("--leaf-evidence", type=Path, default=ROOT / "reports/hx308-gpr/expanded-b-supported/leaf_evidence.tsv")
    parser.add_argument("--branch-audit", type=Path, default=ROOT / "reports/hx308-gpr/expanded-b-supported/boolean_branch_audit.tsv")
    parser.add_argument("--reaction-audit", type=Path, default=ROOT / "reports/hx308-gpr/expanded-b-supported/reaction_gate_audit.tsv")
    parser.add_argument("--lipid-priority", type=Path, default=ROOT / "config/hx308_lipid_priority_genes.tsv")
    parser.add_argument("--eggnog-comparison", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv")
    parser.add_argument("--gene-model-audit", type=Path, default=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/interpro-rescue")
    parser.add_argument("--output", type=Path, default=ROOT / "config/hx308_stage1_interpro_incremental_gpr_decisions.tsv")
    args = parser.parse_args()

    genes = fasta_ids(args.proteins)
    if len(genes) != 9326 or len(set(genes)) != len(genes):
        raise ValueError(f"Expected 9,326 unique HX proteins, got {len(genes)}")
    interpro_rows = compact_interpro_tsv(args.interpro, genes)
    write_tsv(args.gene_interpro, interpro_rows)
    interpro = {row["gene_id"]: row for row in interpro_rows}

    normalized = {row["gene_id"]: row for row in read_tsv(args.normalized)}
    ko = aggregate_rows(read_tsv(args.ko), "gene_id", ["ko_id", "evidence_status"])
    kegg = aggregate_rows(
        read_tsv(args.kegg), "gene_id",
        ["reaction_ids", "ec_numbers", "module_ids", "pathway_ids", "pathway_names", "reaction_names"],
    )
    reaction_candidates = aggregate_rows(
        read_tsv(args.reaction_candidates), "gene_id",
        ["kegg_reaction_id", "ec_number", "rhea_master_ids", "modelseed_reaction_ids", "metacyc_ids"],
    )
    transport_rows = read_tsv(args.transport_candidates)
    transport = {row["gene_id"]: row for row in transport_rows}
    eggnog = read_eggnog(args.eggnog)
    swiss = {row["gene_id"]: row for row in read_tsv(args.swissprot)}
    localization = {row["gene_id"]: row for row in read_tsv(args.localization)}
    ledger = read_tsv(args.ledger)
    template_rows = read_tsv(args.template_ledger)
    clusters = {row["reaction_cluster_id"]: row for row in read_tsv(args.clusters)}
    lipid_priority = {row["gene_id"] for row in read_tsv(args.lipid_priority)}
    eggnog_comparison = {row["gene_id"]: row for row in read_tsv(args.eggnog_comparison)}
    gene_model_audit = {row["gene_id"]: row for row in read_tsv(args.gene_model_audit)}

    ledger_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in ledger:
        if row["hx_gene_id"]:
            ledger_by_gene[row["hx_gene_id"]].append(row)
    template_kegg: dict[str, set[str]] = defaultdict(set)
    template_bigg: dict[str, set[str]] = defaultdict(set)
    for row in template_rows:
        template_kegg[row["template_model"]].update(split_ids(row["kegg_reaction_ids"]))
        template_bigg[row["template_model"]].update(split_ids(row["bigg_reaction_ids"]))
    all_reference_kegg = set().union(*template_kegg.values())
    all_reference_bigg = set().union(*template_bigg.values())

    accepted_rows = read_tsv(args.accepted_union) if args.accepted_union.exists() else []
    accepted_genes = {
        gene for row in accepted_rows if row.get("acceptance_state") == "accepted"
        for gene in re.findall(r"A\d+", row.get("gpr", ""))
    }

    universe_rows: list[dict[str, object]] = []
    funnel: Counter[str] = Counter(total_proteins=len(genes))
    category_counts: dict[str, Counter[str]] = defaultdict(Counter)
    for gene in sorted(genes):
        norm = normalized.get(gene, {})
        egg = eggnog.get(gene, {})
        sw = swiss.get(gene, {})
        ip = interpro[gene]
        kg = kegg.get(gene, defaultdict(set))
        rc = reaction_candidates.get(gene, defaultdict(set))
        ko_ids = set(ko.get(gene, defaultdict(set)).get("ko_id", set())) | set(re.findall(r"K\d{5}", egg.get("KEGG_ko", "")))
        full_ko_reaction_ids = set(kg.get("reaction_ids", set()))
        eggnog_direct_reaction_ids = extract_reactions(egg.get("KEGG_Reaction", ""))
        reaction_ids = full_ko_reaction_ids | set(rc.get("kegg_reaction_id", set())) | eggnog_direct_reaction_ids
        ec_ids = set(kg.get("ec_numbers", set())) | set(rc.get("ec_number", set())) | extract_ec(egg.get("EC", "")) | extract_ec(norm.get("ec_numbers", ""))
        bigg_ids = split_ids(egg.get("BiGG_Reaction", ""))
        tc_ids = split_ids(egg.get("KEGG_TC", ""))
        if norm.get("tcdb_accession"):
            tc_ids.add(norm["tcdb_accession"])
        if gene in transport:
            tc_ids.update(split_ids(transport[gene].get("tcids", "")))
        cazy_ids = split_ids(egg.get("CAZy", ""))
        if norm.get("has_cazy") == "true":
            cazy_ids.add("supplier_CAZy")
        ip_catalytic = ip["interpro_catalytic_candidate"] == "true"
        ip_transport = ip["interpro_transport_candidate"] == "true"
        swiss_classes = classify_description(sw.get("swissprot_title", ""))
        swiss_metabolic = bool(swiss_classes or extract_ec(sw.get("swissprot_title", "")))
        eggnog_functional = bool(extract_reactions(egg.get("KEGG_Reaction", "")) or extract_ec(egg.get("EC", "")) or egg.get("KEGG_TC", "-") != "-" or egg.get("CAZy", "-") != "-")
        template_candidates = ledger_by_gene.get(gene, [])
        evidence_dimensions = []
        if reaction_ids or ec_ids or tc_ids or cazy_ids or norm.get("has_p450") == "true":
            evidence_dimensions.append("curated_identifier")
        if eggnog_functional:
            evidence_dimensions.append("eggnog_orthology")
        if swiss_metabolic:
            evidence_dimensions.append("swissprot_reviewed_homology")
        if ip_catalytic or ip_transport:
            evidence_dimensions.append("interpro_domain_architecture")
        if template_candidates:
            evidence_dimensions.append("reference_or_near_relative_mapping")
        specific_chemistry = bool(reaction_ids or bigg_ids)
        metabolic = bool(evidence_dimensions)
        if specific_chemistry and len(evidence_dimensions) >= 2:
            tier = "A_reaction_resolved_multi_evidence"
        elif (ec_ids or tc_ids) and len(evidence_dimensions) >= 2:
            tier = "B_ec_or_transport_resolved_multi_evidence"
        elif metabolic and len(evidence_dimensions) >= 2:
            tier = "C_family_level_multi_evidence"
        elif ip_catalytic or ip_transport:
            tier = "D_interpro_discovery_only"
        elif metabolic:
            tier = "D_single_dimension_candidate"
        else:
            tier = "not_metabolic_candidate"

        in_ivs = reaction_ids & template_kegg.get("iVS1191", set())
        in_any_reference = reaction_ids & all_reference_kegg
        bigg_in_any = bigg_ids & all_reference_bigg
        outside_reference = (reaction_ids - all_reference_kegg) | (bigg_ids - all_reference_bigg)
        full_ko_outside_reference = full_ko_reaction_ids - all_reference_kegg
        if gene in accepted_genes:
            partition = "accepted_stage1_gpr_gene"
        elif template_candidates:
            partition = "reference_scaffold_candidate_unaccepted"
        elif in_any_reference or bigg_in_any:
            partition = "reference_chemistry_candidate_without_template_leaf_mapping"
        elif outside_reference:
            partition = "reference_external_specific_chemistry_candidate"
        elif metabolic:
            partition = "family_level_requires_reaction_chemistry_identification"
        else:
            partition = "outside_metabolic_candidate_universe"

        context_text = " ".join([
            ";".join(kg.get("pathway_names", set())), ";".join(kg.get("reaction_names", set())),
            egg.get("Description", ""), egg.get("Preferred_name", ""), sw.get("swissprot_title", ""),
            ip["catalytic_descriptions"], ip["transport_descriptions"],
        ])
        categories = classify_metabolic_category(context_text)
        if ip_transport or tc_ids or "transport" in swiss_classes:
            categories.add("transport")
        if gene in lipid_priority:
            categories.add("lipid")
        if metabolic:
            funnel["metabolic_candidate_universe"] += 1
            funnel[tier] += 1
            funnel[partition] += 1
            for category in categories:
                category_counts[category]["candidate_genes"] += 1
                category_counts[category][tier] += 1
                category_counts[category][partition] += 1
        if reaction_ids:
            funnel["genes_with_reaction_id"] += 1
        if ec_ids:
            funnel["genes_with_ec"] += 1
        if ip_catalytic or ip_transport:
            funnel["genes_with_interpro_metabolic_discovery_hit"] += 1

        loc = localization.get(gene, {})
        gene_model_risks = []
        if norm.get("excluded_from_metabolic_gpr") == "true":
            gene_model_risks.append("excluded_from_metabolic_gpr")
        if sw.get("evidence_class") == "partial_fragment_or_fusion_candidate":
            gene_model_risks.append("swissprot_partial_fragment_or_fusion")
        if int(loc.get("protein_length") or 0) >= 2000 or loc.get("tmbed_chunked") == "true":
            gene_model_risks.append("giant_or_chunked_protein")
        audited_class = gene_model_audit.get(gene, {}).get("classification", "")
        if audited_class in {"likely_truncated_gene_model", "likely_false_fusion", "likely_truncated"}:
            gene_model_risks.append(audited_class)
        sequence_mw_readiness = "ready_from_complete_sequence" if loc and loc.get("contains_unknown_residue") == "false" else "provisional_or_unknown_residue"
        if gene in accepted_genes:
            gpr_readiness = "accepted_stage1_gpr"
        elif template_candidates:
            gpr_readiness = "template_candidate_gpr_not_accepted"
        elif specific_chemistry:
            gpr_readiness = "reaction_identifier_without_gpr"
        else:
            gpr_readiness = "no_reaction_level_gpr"
        compartment_readiness = "predicted_compartment_available" if loc.get("wolf_primary_compartment") else "compartment_missing"
        if gene_model_risks:
            ec_readiness = "blocked_gene_model_review"
        elif gene in accepted_genes and compartment_readiness == "predicted_compartment_available":
            ec_readiness = "ready_for_parameter_collection_stage1"
        elif specific_chemistry or template_candidates:
            ec_readiness = "blocked_gpr_or_reaction_acceptance"
        else:
            ec_readiness = "discovery_only_no_reaction_gpr"
        if metabolic:
            funnel[f"enzyme_constraint_{ec_readiness}"] += 1

        universe_rows.append({
            "gene_id": gene, "candidate_tier": tier, "reference_partition": partition,
            "metabolic_categories": ";".join(sorted(categories)) if metabolic else "",
            "evidence_dimension_count": len(evidence_dimensions),
            "evidence_dimensions": ";".join(evidence_dimensions),
            "ko_ids": ";".join(sorted(ko_ids)), "ec_numbers": ";".join(sorted(ec_ids)),
            "kegg_reaction_ids": ";".join(sorted(reaction_ids)), "eggnog_bigg_reaction_ids": ";".join(sorted(bigg_ids)),
            "full_ko_kegg_reaction_ids": ";".join(sorted(full_ko_reaction_ids)),
            "eggnog_direct_kegg_reaction_ids": ";".join(sorted(eggnog_direct_reaction_ids)),
            "rhea_master_ids": ";".join(sorted(rc.get("rhea_master_ids", set()))),
            "modelseed_reaction_ids": ";".join(sorted(rc.get("modelseed_reaction_ids", set()))),
            "metacyc_reaction_ids": ";".join(sorted(rc.get("metacyc_ids", set()))),
            "transport_or_cazy_ids": ";".join(sorted(tc_ids | cazy_ids)),
            "template_candidate_reactions": ";".join(sorted({row["template_reaction_id"] for row in template_candidates})),
            "template_candidate_models": ";".join(sorted({row["template_model"] for row in template_candidates})),
            "specific_reactions_in_ivs": ";".join(sorted(in_ivs)),
            "specific_reactions_in_any_reference": ";".join(sorted(in_any_reference | bigg_in_any)),
            "specific_reactions_outside_all_references": ";".join(sorted(outside_reference)),
            "full_ko_kegg_reactions_outside_all_references": ";".join(sorted(full_ko_outside_reference)),
            "eggnog_description": "" if egg.get("Description") == "-" else egg.get("Description", ""),
            "swissprot_accession": sw.get("swissprot_accession", ""),
            "swissprot_evidence_class": sw.get("evidence_class", ""),
            "swissprot_title": sw.get("swissprot_title", ""),
            "interpro_catalytic_candidate": str(ip_catalytic).lower(),
            "interpro_transport_candidate": str(ip_transport).lower(),
            "interpro_metabolic_analyses": ip["metabolic_analyses"],
            "interpro_metabolic_descriptions": ";".join(filter(None, [ip["catalytic_descriptions"], ip["transport_descriptions"]])),
            "localization": loc.get("wolf_primary_compartment", ""),
            "any_tm": loc.get("tmbed_any_tm", ""),
            "sequence_mw_readiness": sequence_mw_readiness,
            "gpr_readiness": gpr_readiness, "compartment_readiness": compartment_readiness,
            "gene_model_risks": ";".join(gene_model_risks),
            "enzyme_constraint_readiness": ec_readiness,
            "excluded_from_gpr": norm.get("excluded_from_metabolic_gpr", "false"),
            "acceptance_state": (
                "gene_has_accepted_stage1_gpr_but_universe_links_remain_candidates"
                if gene in accepted_genes else "candidate_universe_only_not_accepted_gpr"
            ),
        })

    args.report_dir.mkdir(parents=True, exist_ok=True)
    metabolic_rows = [row for row in universe_rows if row["candidate_tier"] != "not_metabolic_candidate"]
    write_tsv(args.report_dir / "metabolic_candidate_universe.tsv", metabolic_rows)
    external_rows = [row for row in metabolic_rows if row["specific_reactions_outside_all_references"]]
    external_kegg_rows = [
        row for row in external_rows
        if any(re.fullmatch(r"R\d{5}", reaction) for reaction in split_ids(str(row["specific_reactions_outside_all_references"])))
    ]
    full_ko_external_rows = [row for row in metabolic_rows if row["full_ko_kegg_reactions_outside_all_references"]]
    write_tsv(args.report_dir / "reference_external_reaction_candidates.tsv", external_rows)
    write_tsv(args.report_dir / "full_ko_reference_external_reaction_candidates.tsv", full_ko_external_rows)
    category_rows = [
        {"metabolic_category": category, **dict(sorted(counts.items()))}
        for category, counts in sorted(category_counts.items())
    ]
    all_category_fields = sorted({field for row in category_rows for field in row if field != "metabolic_category"})
    write_tsv(args.report_dir / "category_coverage.tsv", category_rows, ["metabolic_category", *all_category_fields])

    # InterPro rescue path 1: reaction-specific KO candidate + independent eggNOG
    # concordance + exact domain/name agreement. Existing hard risk gates remain binding.
    leaf_rows = read_tsv(args.leaf_evidence)
    branch_rows = read_tsv(args.branch_audit)
    reaction_rows = {row["reaction_id"]: row for row in read_tsv(args.reaction_audit)}
    expanded_rows = {row["reaction_id"]: row for row in read_tsv(args.expanded)}
    selected_leaf = {
        (row["reaction_id"], row["template_leaf_id"]): row["hx_gene_id"]
        for row in leaf_rows if row["candidate_selected"] == "true"
    }
    candidates_by_leaf: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in leaf_rows:
        if row["hx_gene_id"]:
            candidates_by_leaf[(row["reaction_id"], row["template_leaf_id"])].append(row)

    leaf_rescue_audit: list[dict[str, object]] = []
    rescued_leaf: dict[tuple[str, str], str] = {}
    reaction_names = {reaction: row["reaction_name"] for reaction, row in reaction_rows.items()}
    for key, candidates in sorted(candidates_by_leaf.items()):
        reaction, leaf = key
        reaction_row = reaction_rows[reaction]
        if reaction_row["lipid_manual_gate"] == "true" or key in selected_leaf:
            continue
        eligible = []
        for candidate in candidates:
            gene = candidate["hx_gene_id"]
            ip = interpro[gene]
            descriptions = split_ids(ip["catalytic_descriptions"]) | split_ids(ip["transport_descriptions"])
            domain_match, match_reason = reaction_domain_match(reaction_names[reaction], descriptions)
            hx_kos = split_ids(candidate["hx_ko_ids"])
            shared_kos = split_ids(candidate["eggnog_shared_ko_ids"])
            hard_risk = bool(candidate["failure_reasons"] or candidate["integrity_gate"] != "PASS")
            eggnog_ok = candidate["eggnog_comparison_class"] in {"exact_concordance", "partial_concordance"} and bool(hx_kos & shared_kos)
            swiss_not_already_strong = candidate["swissprot_evidence_class"] != "strong_full_like"
            passed = bool(hx_kos and eggnog_ok and domain_match and swiss_not_already_strong and not hard_risk)
            leaf_rescue_audit.append({
                "reaction_id": reaction, "reaction_name": reaction_names[reaction], "template_leaf_id": leaf,
                "hx_gene_id": gene, "rescue_path": "KO_eggnog_plus_InterPro_exact_function",
                "hx_ko_ids": candidate["hx_ko_ids"], "eggnog_shared_ko_ids": candidate["eggnog_shared_ko_ids"],
                "swissprot_evidence_class": candidate["swissprot_evidence_class"],
                "interpro_descriptions": ";".join(sorted(descriptions)), "reaction_domain_match": str(domain_match).lower(),
                "match_reason": match_reason, "localization_gate": candidate["localization_gate"],
                "hard_risk_reasons": candidate["failure_reasons"], "candidate_pass": str(passed).lower(),
                "final_leaf_action": "pending_uniqueness_gate" if passed else "unresolved",
            })
            if passed:
                eligible.append(gene)
        if len(set(eligible)) == 1:
            rescued_leaf[key] = eligible[0]
            for row in leaf_rescue_audit:
                if row["reaction_id"] == reaction and row["template_leaf_id"] == leaf and row["hx_gene_id"] == eligible[0]:
                    row["final_leaf_action"] = "unique_leaf_rescue_candidate"
        elif eligible:
            for row in leaf_rescue_audit:
                if row["reaction_id"] == reaction and row["template_leaf_id"] == leaf and row["candidate_pass"] == "true":
                    row["final_leaf_action"] = "unresolved_multiple_passing_paralogs"

    # InterPro rescue path 2: no-KO single-leaf reactions with exact three-model
    # chemistry and the same unique HX RBH from both Aurli1 models.
    ivs_clusters: dict[str, set[str]] = defaultdict(set)
    direct_by_cluster_gene: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in ledger:
        if row["template_model"] == "iVS1191":
            ivs_clusters[row["template_reaction_id"]].add(row["reaction_cluster_id"])
        if row["mapping_basis"] == "Aurli1_direct_RBH_candidate" and row["orthology_classification"] == "rbh":
            direct_by_cluster_gene[(row["reaction_cluster_id"], row["hx_gene_id"])].add(row["template_model"])
    for reaction, reaction_row in sorted(reaction_rows.items()):
        if reaction_row["lipid_manual_gate"] == "true" or reaction in expanded_rows:
            continue
        if not reaction_row["template_gpr"]:
            continue
        branches = gpr_to_dnf_branches(reaction_row["template_gpr"])
        if len(branches) != 1 or len(branches[0]) != 1:
            continue
        leaf = next(iter(branches[0]))
        if (reaction, leaf) in rescued_leaf or (reaction, leaf) in selected_leaf:
            continue
        passing = []
        for cluster_id in sorted(ivs_clusters[reaction]):
            cluster = clusters[cluster_id]
            if not ({"iVS1191", "iCS1079", "iCY1170_DHA"} <= split_ids(cluster["models"])):
                continue
            if "exact_chemistry" not in split_ids(cluster["crosswalk_bases"]):
                continue
            if cluster["gpr_conflict"] != "no_profile_conflict" or cluster["boolean_profiles"] != "single:leaves=1":
                continue
            genes_for_cluster = [
                gene for (candidate_cluster, gene), models in direct_by_cluster_gene.items()
                if candidate_cluster == cluster_id and {"iCS1079", "iCY1170_DHA"} <= models
            ]
            for gene in genes_for_cluster:
                if gene in lipid_priority or normalized.get(gene, {}).get("excluded_from_metabolic_gpr") == "true":
                    continue
                loc_ok, loc_reason = localization_compatible(tuple(sorted(split_ids(reaction_row["reaction_compartments"]))), localization.get(gene, {}))
                ip = interpro[gene]
                descriptions = split_ids(ip["catalytic_descriptions"]) | split_ids(ip["transport_descriptions"])
                domain_match, match_reason = reaction_domain_match(reaction_row["reaction_name"], descriptions)
                giant_risk = int(localization.get(gene, {}).get("protein_length") or 0) >= 2000 or localization.get(gene, {}).get("tmbed_chunked") == "true"
                swiss_risk = swiss.get(gene, {}).get("evidence_class") == "partial_fragment_or_fusion_candidate"
                eggnog_conflict = eggnog_comparison.get(gene, {}).get("comparison_class") == "disjoint_conflict"
                audited_risk = gene_model_audit.get(gene, {}).get("classification", "") in {"likely_truncated_gene_model", "likely_false_fusion", "likely_truncated"}
                high_coverage_rbh = all(
                    row["orthology_quality_tier"] == "high_coverage"
                    for row in ledger
                    if row["reaction_cluster_id"] == cluster_id and row["hx_gene_id"] == gene
                    and row["mapping_basis"] == "Aurli1_direct_RBH_candidate"
                    and row["template_model"] in {"iCS1079", "iCY1170_DHA"}
                )
                passed = loc_ok and domain_match and high_coverage_rbh and not (giant_risk or swiss_risk or eggnog_conflict or audited_risk)
                hard_risks = []
                if giant_risk: hard_risks.append("giant_or_chunked_gene_model_risk")
                if swiss_risk: hard_risks.append("swissprot_partial_fragment_or_fusion")
                if eggnog_conflict: hard_risks.append("eggnog_disjoint_conflict")
                if audited_risk: hard_risks.append("audited_gene_model_risk")
                if not high_coverage_rbh: hard_risks.append("RBH_not_high_coverage")
                leaf_rescue_audit.append({
                    "reaction_id": reaction, "reaction_name": reaction_row["reaction_name"], "template_leaf_id": leaf,
                    "hx_gene_id": gene, "rescue_path": "exact_three_model_chemistry_unique_dual_Aurli_RBH_plus_InterPro",
                    "hx_ko_ids": "", "eggnog_shared_ko_ids": "", "swissprot_evidence_class": swiss.get(gene, {}).get("evidence_class", ""),
                    "interpro_descriptions": ";".join(sorted(descriptions)), "reaction_domain_match": str(domain_match).lower(),
                    "match_reason": match_reason, "localization_gate": loc_reason,
                    "hard_risk_reasons": ";".join(hard_risks),
                    "candidate_pass": str(passed).lower(), "final_leaf_action": "pending_uniqueness_gate" if passed else "unresolved",
                })
                if passed:
                    passing.append(gene)
        if len(set(passing)) == 1:
            rescued_leaf[(reaction, leaf)] = passing[0]
            for row in leaf_rescue_audit:
                if row["reaction_id"] == reaction and row["template_leaf_id"] == leaf and row["hx_gene_id"] == passing[0]:
                    row["final_leaf_action"] = "unique_leaf_rescue_candidate"
        elif passing:
            for row in leaf_rescue_audit:
                if row["reaction_id"] == reaction and row["template_leaf_id"] == leaf and row["candidate_pass"] == "true":
                    row["final_leaf_action"] = "unresolved_multiple_passing_paralogs"

    # Convert unique leaf rescues to full Boolean-rule proposals. These remain
    # review-required until their explicit curation state is accepted below.
    proposals: list[dict[str, object]] = []
    branches_by_reaction: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in branch_rows:
        branches_by_reaction[row["reaction_id"]].append(row)
    for reaction, rows in sorted(branches_by_reaction.items()):
        if reaction_rows[reaction]["lipid_manual_gate"] == "true":
            continue
        existing_branches = gpr_to_dnf_branches(expanded_rows[reaction]["proposed_gpr"]) if reaction in expanded_rows else []
        rescued_branches = []
        rescue_refs = []
        for row in rows:
            template_leaves = set(row["template_branch"].split(" and "))
            mapped = []
            complete = True
            used_rescue = False
            for leaf in template_leaves:
                if (reaction, leaf) in selected_leaf:
                    mapped.append(selected_leaf[(reaction, leaf)])
                elif (reaction, leaf) in rescued_leaf:
                    mapped.append(rescued_leaf[(reaction, leaf)])
                    rescue_refs.append(f"{reaction}:{leaf}:{rescued_leaf[(reaction, leaf)]}")
                    used_rescue = True
                else:
                    complete = False
                    break
            if complete and used_rescue:
                rescued_branches.append(mapped)
        if not rescued_branches:
            continue
        proposed = render_dnf([*existing_branches, *rescued_branches])
        proposals.append({
            "decision_id": f"GPR_IPR_{reaction}", "reaction_id": reaction, "proposed_gpr": proposed,
            "acceptance_state": "proposed_B_supported_pending_manual_review", "evidence_grade": "B_supported_proposal",
            "decision_source": "InterPro109_incremental_rescue_with_existing_reaction_specific_evidence",
            "evidence_refs": f"reports/hx308-gpr/interpro-rescue/leaf_rescue_audit.tsv#{'|'.join(sorted(set(rescue_refs)))}",
            "curator": "", "notes": "InterPro is corroborating only; full rule preserves existing complete branches and adds only fully supported branches. Manual substrate/paralog review still required.",
        })

    # No proposal is silently accepted. An empty accepted incremental file is
    # deliberate unless an explicit curator-reviewed allowlist is added later.
    accepted_incremental: list[dict[str, object]] = []
    write_tsv(args.output, accepted_incremental, DECISION_FIELDS)
    write_tsv(args.report_dir / "interpro_incremental_proposals.tsv", proposals, DECISION_FIELDS)
    leaf_fields = [
        "reaction_id", "reaction_name", "template_leaf_id", "hx_gene_id", "rescue_path",
        "hx_ko_ids", "eggnog_shared_ko_ids", "swissprot_evidence_class", "interpro_descriptions",
        "reaction_domain_match", "match_reason", "localization_gate", "hard_risk_reasons",
        "candidate_pass", "final_leaf_action",
    ]
    write_tsv(args.report_dir / "leaf_rescue_audit.tsv", leaf_rescue_audit, leaf_fields)

    summary = {
        "scope": "all 9,326 HX-308 proteins plus reference-internal InterPro GPR rescue",
        "interpro_version": "InterProScan 5.78-109.0 / InterPro 109.0",
        "funnel": dict(sorted(funnel.items())),
        "metabolic_categories": {category: dict(sorted(counts.items())) for category, counts in sorted(category_counts.items())},
        "interpro_gene_summary": {
            "rows": len(interpro_rows),
            "proteins_with_any_match": sum(int(row["match_rows"]) > 0 for row in interpro_rows),
            "proteins_with_catalytic_candidate": sum(row["interpro_catalytic_candidate"] == "true" for row in interpro_rows),
            "proteins_with_transport_candidate": sum(row["interpro_transport_candidate"] == "true" for row in interpro_rows),
        },
        "reference_external_chemistry": {
            "full_ko_union_genes_with_external_kegg_reaction": len(full_ko_external_rows),
            "full_ko_union_unique_external_kegg_reactions": len({reaction for row in full_ko_external_rows for reaction in split_ids(str(row["full_ko_kegg_reactions_outside_all_references"]))}),
            "full_ko_union_external_genes_with_interpro_catalytic_or_transport_evidence": sum(row["interpro_catalytic_candidate"] == "true" or row["interpro_transport_candidate"] == "true" for row in full_ko_external_rows),
            "genes_with_external_kegg_reaction_including_direct_eggnog_fields": len(external_kegg_rows),
            "genes_with_any_external_kegg_or_bigg_reaction": len(external_rows),
            "unique_kegg_reactions": len({reaction for row in external_rows for reaction in split_ids(str(row["specific_reactions_outside_all_references"])) if re.fullmatch(r"R\d{5}", reaction)}),
            "external_kegg_genes_with_interpro_catalytic_or_transport_evidence": sum(row["interpro_catalytic_candidate"] == "true" or row["interpro_transport_candidate"] == "true" for row in external_kegg_rows),
            "policy": "missing-chemistry queue only; reaction identity, stoichiometry, direction, compartment and GPR require separate acceptance",
        },
        "gpr_rescue": {
            "unresolved_original_or_branches_audited": sum(row["branch_action"] == "unresolved_OR_branch" for row in branch_rows),
            "leaf_candidates_evaluated": len(leaf_rescue_audit),
            "leaf_audit_action_counts": dict(sorted(Counter(str(row["final_leaf_action"]) for row in leaf_rescue_audit).items())),
            "unique_leaf_rescue_candidates": len(rescued_leaf),
            "reaction_level_incremental_proposals": len(proposals),
            "accepted_incremental_decisions": 0,
            "zero_acceptance_reason": "InterPro-derived proposals require explicit manual substrate/paralog review; domain evidence never self-accepts a GPR.",
            "lipid_reactions_modified": 0,
        },
        "guardrails": [
            "InterPro/Pfam/CDD/PANTHER evidence alone is discovery-only and never an accepted GPR.",
            "A rescue proposal requires unchanged reference chemistry, positive localization, no hard gene-model/conflict gate, unique candidate logic and exact enzyme-class plus substrate/family description agreement.",
            "No lipid manual decision, PUFA synthase rule or Pfa dependency is modified.",
            "Reference-external candidates identify missing chemistry work; they are not silently added to the iVS scaffold.",
        ],
        "input_hashes": {
            "proteins": sha256(args.proteins), "interpro_tsv": sha256(args.interpro),
            "interpro_summary": sha256(args.interpro_summary), "normalized_supplier_annotation": sha256(args.normalized),
            "full_ko_evidence": sha256(args.ko), "full_ko_kegg_mapping": sha256(args.kegg),
            "full_reaction_candidates": sha256(args.reaction_candidates),
            "full_transport_candidates": sha256(args.transport_candidates),
            "eggnog_annotations": sha256(args.eggnog), "swissprot": sha256(args.swissprot),
            "localization_topology": sha256(args.localization), "candidate_ledger": sha256(args.ledger),
            "reaction_template_ledger": sha256(args.template_ledger), "reaction_clusters": sha256(args.clusters),
            "expanded_decisions": sha256(args.expanded), "accepted_expanded_lipid_union": sha256(args.accepted_union),
            "eggnog_ko_comparison": sha256(args.eggnog_comparison), "gene_model_audit": sha256(args.gene_model_audit),
        },
        "outputs": {
            "gene_level_interpro_evidence": str(args.gene_interpro.relative_to(ROOT)),
            "metabolic_candidate_universe": str((args.report_dir / "metabolic_candidate_universe.tsv").relative_to(ROOT)),
            "reference_external_reaction_candidates": str((args.report_dir / "reference_external_reaction_candidates.tsv").relative_to(ROOT)),
            "full_ko_reference_external_reaction_candidates": str((args.report_dir / "full_ko_reference_external_reaction_candidates.tsv").relative_to(ROOT)),
            "category_coverage": str((args.report_dir / "category_coverage.tsv").relative_to(ROOT)),
            "leaf_rescue_audit": str((args.report_dir / "leaf_rescue_audit.tsv").relative_to(ROOT)),
            "incremental_proposals": str((args.report_dir / "interpro_incremental_proposals.tsv").relative_to(ROOT)),
            "accepted_incremental_decisions": str(args.output.relative_to(ROOT)),
        },
    }
    (args.report_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (args.report_dir / "README.md").write_text(
        "# Full-proteome InterPro metabolic universe and GPR rescue\n\n"
        f"All **{len(genes):,}** HX-308 proteins were audited. The candidate universe contains "
        f"**{funnel['metabolic_candidate_universe']:,} genes** across identifier, eggNOG, reviewed-homology, "
        "InterPro and reference-orthology dimensions. `metabolic_candidate_universe.tsv` separates genes already "
        "linked to the reference scaffold from specific reaction chemistry absent from all three references and "
        "family-level candidates whose chemistry is still unknown. The full-KO union identifies **981 KEGG reactions "
        "across 759 genes** outside all three reference models; **652** of those genes also have catalytic or transport "
        "InterPro evidence. These are a missing-chemistry queue, not silently accepted reactions.\n\n"
        f"Enzyme-constraint readiness is explicit per gene: **{funnel['enzyme_constraint_ready_for_parameter_collection_stage1']}** "
        "genes are linked to an accepted Stage-1 GPR with predicted compartment and no current gene-model risk; all "
        "others remain blocked by gene-model review, GPR/reaction acceptance, or reaction-level discovery.\n\n"
        f"The GPR rescue audit rechecked **{sum(row['branch_action'] == 'unresolved_OR_branch' for row in branch_rows):,}** "
        f"unresolved original OR branches plus unaccepted single-leaf reactions. It produced **{len(proposals)}** "
        "reaction-level proposals and **0 automatically accepted decisions**. This is intentional: InterPro is a "
        "corroborating dimension, not a substrate/compartment/Boolean assignment. Proposals retain manual review state.\n\n"
        "No lipid override, PUFA synthase rule, Pfa dependency or reaction chemistry was modified.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
