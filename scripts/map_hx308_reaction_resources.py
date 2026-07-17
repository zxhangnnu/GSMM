#!/usr/bin/env python3
"""Map HX-308 KO/EC/TCDB evidence to chemistry and transport candidates."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.reaction_mapping.resources import (  # noqa: E402
    classify_lipid_pathways,
    classify_tc_mechanism,
    load_modelseed_reactions,
    load_rhea_records,
    load_rhea_xrefs,
    load_tcdb_records,
)


def split_values(value: str, separator: str = ";") -> list[str]:
    return [item.strip() for item in (value or "").split(separator) if item.strip()]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def compact_modelseed(rows: list[dict[str, str]]) -> tuple[str, str, str, str]:
    ids = sorted({row["id"] for row in rows})
    equations = sorted({row.get("equation", "") for row in rows if row.get("equation")})
    statuses = sorted({row.get("status", "") for row in rows if row.get("status")})
    reversibility = sorted({row.get("reversibility", "") for row in rows if row.get("reversibility")})
    return ";".join(ids), " || ".join(equations), ";".join(statuses), ";".join(reversibility)


def reaction_rows(ko_path: Path, annotation_path: Path, resource_root: Path) -> list[dict[str, str]]:
    rhea_root = resource_root / "rhea/141"
    records = load_rhea_records(rhea_root / "rhea-reactions.txt.gz")
    kegg_xrefs = load_rhea_xrefs(rhea_root / "rhea2kegg_reaction.tsv")
    ec_xrefs = load_rhea_xrefs(rhea_root / "rhea2ec.tsv")
    metacyc_by_master: dict[str, set[str]] = defaultdict(set)
    metacyc_direction_by_master: dict[str, set[str]] = defaultdict(set)
    with (rhea_root / "rhea2metacyc.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metacyc_by_master[row["MASTER_ID"]].add(row["ID"])
            metacyc_direction_by_master[row["MASTER_ID"]].add(f"{row['ID']}:{row['DIRECTION']}")

    modelseed_paths = sorted((resource_root / "modelseed/v1.1.2").glob("reaction_*.tsv"))
    modelseed = load_modelseed_reactions(modelseed_paths)
    rows: list[dict[str, str]] = []
    covered_gene_ec: set[tuple[str, str]] = set()

    with ko_path.open(encoding="utf-8", newline="") as handle:
        for source in csv.DictReader(handle, delimiter="\t"):
            for ec in split_values(source.get("ec_numbers", "")):
                covered_gene_ec.add((source["gene_id"], ec))
            for kegg_id in split_values(source.get("reaction_ids", "")):
                rhea_hits = kegg_xrefs.get(kegg_id, [])
                master_ids = sorted({hit["MASTER_ID"] for hit in rhea_hits})
                directed_ids = sorted({hit["RHEA_ID"] for hit in rhea_hits})
                direction_codes = sorted({hit["DIRECTION"] for hit in rhea_hits})
                definitions = [records.get(master, {}).get("DEFINITION", "") for master in master_ids]
                equations = [records.get(master, {}).get("EQUATION", "") for master in master_ids]
                ms_hits = modelseed["KEGG"].get(kegg_id, [])
                ms_ids, ms_equations, ms_status, ms_rev = compact_modelseed(ms_hits)
                cross_source = "KofamScan" in source.get("ko_source", "") and ";" in source.get("ko_source", "")
                chemistry = "rhea_curated" if any(equations) else "modelseed_crosscheck" if ms_ids else "unresolved"
                rows.append({
                    "gene_id": source["gene_id"],
                    "mapping_basis": "KO_to_KEGG_REACTION",
                    "ko_id": source.get("ko_id", ""),
                    "ec_number": ";".join(split_values(source.get("ec_numbers", ""))),
                    "kegg_reaction_id": kegg_id,
                    "rhea_master_ids": ";".join(master_ids),
                    "rhea_directed_ids": ";".join(directed_ids),
                    "rhea_definition": " || ".join(filter(None, definitions)),
                    "rhea_equation_chebi": " || ".join(filter(None, equations)),
                    "rhea_direction_prior": ";".join(direction_codes),
                    "modelseed_reaction_ids": ms_ids,
                    "modelseed_equation": ms_equations,
                    "modelseed_status": ms_status,
                    "modelseed_reversibility_prior": ms_rev,
                    "metacyc_ids": ";".join(sorted({item for master in master_ids for item in metacyc_by_master.get(master, set())})),
                    "metacyc_direction_priors": ";".join(sorted({item for master in master_ids for item in metacyc_direction_by_master.get(master, set())})),
                    "chemistry_evidence": chemistry,
                    "functional_evidence": source.get("ko_source", ""),
                    "candidate_grade": "A_candidate" if cross_source and chemistry == "rhea_curated" else "B_review",
                    "direction_scope": "database_prior_only_not_condition_thermodynamics",
                })

    with annotation_path.open(encoding="utf-8", newline="") as handle:
        for source in csv.DictReader(handle, delimiter="\t"):
            for ec in split_values(source.get("ec_numbers", "")):
                if (source["gene_id"], ec) in covered_gene_ec:
                    continue
                for hit in ec_xrefs.get(ec, []):
                    master = hit["MASTER_ID"]
                    record = records.get(master, {})
                    ms_ids, ms_equations, ms_status, ms_rev = compact_modelseed(modelseed["EC"].get(ec, []))
                    rows.append({
                        "gene_id": source["gene_id"],
                        "mapping_basis": "supplier_EC_to_Rhea",
                        "ko_id": "",
                        "ec_number": ec,
                        "kegg_reaction_id": "",
                        "rhea_master_ids": master,
                        "rhea_directed_ids": hit["RHEA_ID"],
                        "rhea_definition": record.get("DEFINITION", ""),
                        "rhea_equation_chebi": record.get("EQUATION", ""),
                        "rhea_direction_prior": hit["DIRECTION"],
                        "modelseed_reaction_ids": ms_ids,
                        "modelseed_equation": ms_equations,
                        "modelseed_status": ms_status,
                        "modelseed_reversibility_prior": ms_rev,
                        "metacyc_ids": ";".join(sorted(metacyc_by_master.get(master, set()))),
                        "metacyc_direction_priors": ";".join(sorted(metacyc_direction_by_master.get(master, set()))),
                        "chemistry_evidence": "rhea_curated",
                        "functional_evidence": "supplier_EC_text_parse",
                        "candidate_grade": "B_review",
                        "direction_scope": "database_prior_only_not_condition_thermodynamics",
                    })
    return rows


def transport_rows(annotation_path: Path, tcdb_path: Path) -> list[dict[str, str]]:
    tcdb = load_tcdb_records(tcdb_path)
    rows: list[dict[str, str]] = []
    with annotation_path.open(encoding="utf-8", newline="") as handle:
        for source in csv.DictReader(handle, delimiter="\t"):
            accession = source.get("tcdb_accession", "")
            if not accession:
                continue
            hits = tcdb.get(accession, [])
            if not hits:
                rows.append({
                    "gene_id": source["gene_id"], "supplier_tcdb_accession": accession,
                    "tcdb_match_status": "not_found_in_2026_snapshot", "tcids": "", "tc_descriptions": "",
                    "transport_family_mechanism": "unresolved_transport_mechanism", "candidate_grade": "C",
                    "substrate_status": "unresolved", "coupling_status": "unresolved", "membrane_status": "unresolved",
                    "direction_prior": "unspecified_requires_topology_gradient_and_compartment",
                    "transyt_status": "not_run_external_upload_not_authorized_and_database_version_unresolved",
                })
                continue
            mechanisms, grades = zip(*(classify_tc_mechanism(hit["tcid"]) for hit in hits))
            rows.append({
                "gene_id": source["gene_id"], "supplier_tcdb_accession": accession,
                "tcdb_match_status": "exact_accession_in_snapshot", "tcids": ";".join(sorted({hit["tcid"] for hit in hits})),
                "tc_descriptions": " || ".join(sorted({hit["description"] for hit in hits})),
                "transport_family_mechanism": ";".join(sorted(set(mechanisms))),
                "candidate_grade": "C" if "C" in grades else "B",
                "substrate_status": "description_only_not_controlled_metabolite",
                "coupling_status": "family_prior_only_requires_manual_review",
                "membrane_status": "requires_localization_and_topology",
                "direction_prior": "unspecified_requires_topology_gradient_and_compartment",
                "transyt_status": "not_run_external_upload_not_authorized_and_database_version_unresolved",
            })
    return rows


def lipid_rows(enhanced_path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with enhanced_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        for values in reader:
            row = dict(zip(header, values))
            gene_id = row.get("GeneID") or row.get("gene_id") or values[0]
            text = " | ".join(values)
            for hit in classify_lipid_pathways(text):
                subunit = ""
                if hit["category"] == "pufa_synthase_pks":
                    for label in ("A", "B", "C"):
                        if f"subunit {label}" in text or f"ORF-{label}" in text:
                            subunit = f"ORF-{label}"
                    representation = "overall_lumped_complex_member_and_mechanistic_partial_evidence"
                    equation_policy = "do_not_infer_overall_DHA_or_EPA_stoichiometry_from_domains"
                else:
                    representation = hit["representation"]
                    equation_policy = "map_only_to_curated_balanced_chain_specific_reaction"
                rows.append({
                    "gene_id": gene_id,
                    "pathway_category": hit["category"],
                    "pufa_subunit": subunit,
                    "representation_level": representation,
                    "compartment_hint": hit["compartment_hint"],
                    "annotation_excerpt": text[:1000],
                    "equation_policy": equation_policy,
                    "evidence_status": "partial_gene_evidence_requires_domain_and_chemistry_review",
                })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ko-mapping", type=Path, default=Path("data/processed/hx308/annotation/hx308_gene_ko_kegg_mapping.tsv"))
    parser.add_argument("--annotation", type=Path, default=Path("data/interim/hx308/annotation/hx308_annotation_evidence.tsv"))
    parser.add_argument("--enhanced-annotation", type=Path, default=Path("data/raw/hx308/intake/02_genome_annotation/Gene.Description.Anotation.xls"))
    parser.add_argument("--resource-root", type=Path, default=Path("data/external/hx308/reaction-resources"))
    parser.add_argument("--output-reactions", type=Path, default=Path("data/processed/hx308/reaction_mapping/hx308_reaction_candidates.tsv"))
    parser.add_argument("--output-transports", type=Path, default=Path("data/processed/hx308/reaction_mapping/hx308_transport_candidates.tsv"))
    parser.add_argument("--output-lipid", type=Path, default=Path("data/processed/hx308/reaction_mapping/hx308_lipid_pathway_candidates.tsv"))
    parser.add_argument("--summary-json", type=Path, default=Path("reports/hx308-reaction-resources/mapping_summary.json"))
    parser.add_argument("--summary-md", type=Path, default=Path("reports/hx308-reaction-resources/summary.md"))
    args = parser.parse_args()

    reactions = reaction_rows(args.ko_mapping, args.annotation, args.resource_root)
    transports = transport_rows(args.annotation, args.resource_root / "tcdb/2026-07-16/tcdb.faa")
    lipids = lipid_rows(args.enhanced_annotation)
    reaction_fields = ["gene_id", "mapping_basis", "ko_id", "ec_number", "kegg_reaction_id", "rhea_master_ids", "rhea_directed_ids", "rhea_definition", "rhea_equation_chebi", "rhea_direction_prior", "modelseed_reaction_ids", "modelseed_equation", "modelseed_status", "modelseed_reversibility_prior", "metacyc_ids", "metacyc_direction_priors", "chemistry_evidence", "functional_evidence", "candidate_grade", "direction_scope"]
    transport_fields = ["gene_id", "supplier_tcdb_accession", "tcdb_match_status", "tcids", "tc_descriptions", "transport_family_mechanism", "candidate_grade", "substrate_status", "coupling_status", "membrane_status", "direction_prior", "transyt_status"]
    lipid_fields = ["gene_id", "pathway_category", "pufa_subunit", "representation_level", "compartment_hint", "annotation_excerpt", "equation_policy", "evidence_status"]
    write_tsv(args.output_reactions, reactions, reaction_fields)
    write_tsv(args.output_transports, transports, transport_fields)
    write_tsv(args.output_lipid, lipids, lipid_fields)

    summary = {
        "reaction_candidate_rows": len(reactions),
        "reaction_candidate_genes": len({row["gene_id"] for row in reactions}),
        "rhea_chemistry_rows": sum(row["chemistry_evidence"] == "rhea_curated" for row in reactions),
        "modelseed_crossreferenced_rows": sum(bool(row["modelseed_reaction_ids"]) for row in reactions),
        "candidate_grades": Counter(row["candidate_grade"] for row in reactions),
        "transport_candidate_rows": len(transports),
        "transport_exact_tcdb_matches": sum(row["tcdb_match_status"] == "exact_accession_in_snapshot" for row in transports),
        "transport_grades": Counter(row["candidate_grade"] for row in transports),
        "lipid_candidate_rows": len(lipids),
        "lipid_candidate_genes": len({row["gene_id"] for row in lipids}),
        "lipid_categories": Counter(row["pathway_category"] for row in lipids),
        "pufa_orf_members": sorted({row["gene_id"] for row in lipids if row["pufa_subunit"]}),
        "limitations": [
            "Rhea and ModelSEED direction fields are database priors, not condition-specific thermodynamic bounds.",
            "TCDB accession matches identify reference systems/families; substrate, coupling, membrane and direction remain candidates.",
            "TranSyT was not run because the web database has no exposed version and project protein upload was not authorized.",
            "PUFA synthase overall chemistry is not invented when databases lack a balanced DHA/EPA lumped reaction; ORF-A/B/C module evidence remains partial.",
        ],
    }
    args.summary_json.parent.mkdir(parents=True, exist_ok=True)
    args.summary_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=dict) + "\n", encoding="utf-8")
    args.summary_md.write_text(
        "# HX-308 reaction chemistry and transport candidate mapping\n\n"
        f"- Reaction rows: {len(reactions):,}; genes: {summary['reaction_candidate_genes']:,}; Rhea chemistry rows: {summary['rhea_chemistry_rows']:,}.\n"
        f"- ModelSEED cross-referenced rows: {summary['modelseed_crossreferenced_rows']:,}.\n"
        f"- Supplier TCDB rows: {len(transports):,}; exact accessions in snapshot: {summary['transport_exact_tcdb_matches']:,}.\n"
        f"- Lipid/PUFA rows: {len(lipids):,}; genes: {summary['lipid_candidate_genes']:,}; ORF members: {', '.join(summary['pufa_orf_members'])}.\n\n"
        "## Interpretation boundary\n\n"
        "These outputs are candidate ledgers, not model-ready reactions. Rhea/ModelSEED directions are source priors only. "
        "Transport substrate, coupling, membrane and direction require topology/localization and biological review. "
        "The PUFA synthase layer explicitly separates the overall lumped complex from mechanistic module evidence and does not invent a net DHA/EPA equation.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, default=dict))


if __name__ == "__main__":
    main()
