#!/usr/bin/env python3
"""Map the complete JGI Aurli1 proteome to HX-308 using bidirectional DIAMOND.

Strict RBH, one-way, near-best paralog, and unmapped evidence are kept
separate.  No output from this script is an accepted GPR.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.aurli1_orthology import (  # noqa: E402
    DIAMOND_FIELDS,
    classify_aurli1_orthologs,
    fasta_ids,
    read_diamond_hits,
)
from gsmm.gpr.multimodel import lipid_categories, parse_sbml_templates  # noqa: E402


MAPPING_FIELDS = (
    "aurli1_gene_id", "classification", "quality_tier", "best_hx_gene_id",
    "reciprocal_best", "pident", "alignment_length", "evalue", "bitscore",
    "aurli1_length", "hx_length", "aurli1_coverage", "hx_coverage",
    "near_best_hx_count", "near_best_hx_gene_ids", "near_best_bitscore_ratio",
    "acceptance_state",
)
CANDIDATE_FIELDS = (
    "aurli1_gene_id", "hx_gene_id", "near_best_rank", "bitscore_ratio_to_best",
    "reciprocal_best", "quality_tier", "pident", "alignment_length", "evalue",
    "bitscore", "aurli1_length", "hx_length", "aurli1_coverage", "hx_coverage",
    "acceptance_state",
)
MODEL_LEAF_FIELDS = (
    "model_id", "aurli1_gene_id", "reaction_count", "reaction_ids",
    "lipid_categories", "classification", "quality_tier", "best_hx_gene_id",
    "reciprocal_best", "pident", "bitscore", "aurli1_coverage", "hx_coverage",
    "near_best_hx_count", "near_best_hx_gene_ids", "gpr_evidence_priority",
    "acceptance_state",
)
LIPID_FIELDS = (
    "lipid_category", "model_id", "reaction_id", "reaction_name", "template_gpr",
    "aurli1_gene_id", "classification", "quality_tier", "best_hx_gene_id",
    "pident", "bitscore", "aurli1_coverage", "hx_coverage",
    "near_best_hx_gene_ids", "interpretation", "acceptance_state",
)
PRIORITY_GENE_FIELDS = (
    "hx_gene_id", "priority_family", "aurli1_gene_id", "classification",
    "quality_tier", "pident", "bitscore", "aurli1_length", "hx_length",
    "aurli1_coverage", "hx_coverage", "near_best_hx_gene_ids", "model_ids",
    "model_reaction_count", "model_reaction_ids", "model_lipid_categories",
    "manual_review_requirement", "orthology_interpretation", "acceptance_state",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def run(command: list[str]) -> None:
    subprocess.run(command, check=True)


def run_diamond(
    diamond: Path,
    hx_fasta: Path,
    aurli1_fasta: Path,
    output_dir: Path,
    threads: int,
    *,
    execute: bool = True,
) -> list[list[str]]:
    output_dir.mkdir(parents=True, exist_ok=True)
    aurli_db = output_dir / "aurli1"
    hx_db = output_dir / "hx308"
    commands = [
        [str(diamond), "makedb", "--in", str(aurli1_fasta), "--db", str(aurli_db)],
        [str(diamond), "makedb", "--in", str(hx_fasta), "--db", str(hx_db)],
    ]
    outfmt = ["6", *DIAMOND_FIELDS]
    commands.extend([
        [
            str(diamond), "blastp", "--query", str(hx_fasta), "--db", str(aurli_db),
            "--out", str(output_dir / "hx308_vs_aurli1.tsv"), "--max-target-seqs", "50",
            "--evalue", "1e-5", "--very-sensitive", "--threads", str(threads),
            "--outfmt", *outfmt,
        ],
        [
            str(diamond), "blastp", "--query", str(aurli1_fasta), "--db", str(hx_db),
            "--out", str(output_dir / "aurli1_vs_hx308.tsv"), "--max-target-seqs", "50",
            "--evalue", "1e-5", "--very-sensitive", "--threads", str(threads),
            "--outfmt", *outfmt,
        ],
    ])
    if execute:
        for command in commands:
            run(command)
    return commands


def evidence_priority(row: dict[str, str]) -> str:
    if row["classification"] == "rbh" and row["quality_tier"] == "high_coverage":
        return "1_direct_high_coverage_RBH_candidate"
    if row["classification"] == "rbh":
        return "2_partial_RBH_candidate"
    if row["classification"] == "one_way":
        return "3_one_way_candidate"
    if row["classification"] == "ambiguous":
        return "4_near_best_paralog_set_requires_adjudication"
    return "5_unmapped"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--aurli1-fasta", type=Path,
        default=ROOT / "data/external/hx308/aurli1_proteome/Aurli1_GeneCatalog_proteins_20120618.aa.fasta",
    )
    parser.add_argument(
        "--hx-fasta", type=Path,
        default=ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep",
    )
    parser.add_argument("--diamond", type=Path, default=ROOT / "data/external/hx308/software/diamond-2.2.4/diamond")
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--near-best-ratio", type=float, default=0.95)
    parser.add_argument("--skip-search", action="store_true")
    parser.add_argument(
        "--model-dir", type=Path,
        default=ROOT / "data/external/hx308/reference_models/models",
    )
    parser.add_argument(
        "--lipid-priority", type=Path,
        default=ROOT / "config/hx308_lipid_priority_genes.tsv",
    )
    parser.add_argument(
        "--output-dir", type=Path,
        default=ROOT / "data/processed/hx308/gpr/aurli1_orthology",
    )
    parser.add_argument(
        "--report-dir", type=Path,
        default=ROOT / "reports/hx308-gpr/aurli1-orthology",
    )
    args = parser.parse_args()

    commands = run_diamond(
        args.diamond, args.hx_fasta, args.aurli1_fasta, args.output_dir, args.threads,
        execute=not args.skip_search,
    )
    hx_to_aurli_path = args.output_dir / "hx308_vs_aurli1.tsv"
    aurli_to_hx_path = args.output_dir / "aurli1_vs_hx308.tsv"
    if not hx_to_aurli_path.exists() or not aurli_to_hx_path.exists():
        raise FileNotFoundError("Bidirectional DIAMOND outputs are required; rerun without --skip-search")

    aurli_ids = fasta_ids(args.aurli1_fasta, aurli1=True)
    hx_ids = fasta_ids(args.hx_fasta)
    if len(aurli_ids) != len(set(aurli_ids)):
        raise ValueError("Normalized Aurli1 IDs are not unique")
    if len(hx_ids) != len(set(hx_ids)):
        raise ValueError("HX-308 protein IDs are not unique")
    aurli_to_hx = read_diamond_hits(aurli_to_hx_path, normalize_query_aurli1=True)
    hx_to_aurli = read_diamond_hits(hx_to_aurli_path, normalize_subject_aurli1=True)
    mappings, near_candidates = classify_aurli1_orthologs(
        aurli_ids, aurli_to_hx, hx_to_aurli, near_best_ratio=args.near_best_ratio
    )
    mapping_by_id = {str(row["aurli1_gene_id"]): row for row in mappings}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.report_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output_dir / "aurli1_to_hx308_orthology.tsv", MAPPING_FIELDS, mappings)
    write_tsv(args.output_dir / "aurli1_near_best_hx_candidates.tsv", CANDIDATE_FIELDS, near_candidates)

    model_specs = (("iCS1079", "iCS1079.xml"), ("iCY1170_DHA", "iCY1170_DHA.xml"))
    audits = [parse_sbml_templates(args.model_dir / filename, model) for model, filename in model_specs]
    leaf_uses: dict[str, list[tuple[str, object]]] = defaultdict(list)
    for audit in audits:
        for reaction in audit.reactions:
            for leaf in reaction.genes:
                leaf_uses[leaf].append((audit.model_id, reaction))
    leaf_rows: list[dict[str, object]] = []
    lipid_rows: list[dict[str, object]] = []
    reaction_status: Counter[str] = Counter()
    for audit in audits:
        reactions_by_leaf: dict[str, list[object]] = defaultdict(list)
        for reaction in audit.reactions:
            for leaf in reaction.genes:
                reactions_by_leaf[leaf].append(reaction)
            classes = [mapping_by_id.get(leaf, {"classification": "unmapped"})["classification"] for leaf in reaction.genes]
            if reaction.gpr:
                reaction_status["all_leaves_rbh" if classes and all(c == "rbh" for c in classes) else "partly_or_not_rbh"] += 1
        for leaf, reactions in sorted(reactions_by_leaf.items()):
            row = mapping_by_id.get(leaf)
            if row is None:
                row = {field: "" for field in MAPPING_FIELDS}
                row.update({"aurli1_gene_id": leaf, "classification": "unmapped", "quality_tier": "not_in_fasta", "acceptance_state": "orthology_evidence_only_not_accepted_gpr"})
            leaf_rows.append({
                **row,
                "model_id": audit.model_id,
                "reaction_count": len(reactions),
                "reaction_ids": ";".join(sorted(reaction.reaction_id for reaction in reactions)),
                "lipid_categories": ";".join(sorted({category for reaction in reactions for category in lipid_categories(reaction)})),
                "gpr_evidence_priority": evidence_priority(row),
            })
        for reaction in audit.reactions:
            categories = lipid_categories(reaction)
            if not categories or not reaction.genes:
                continue
            for category in categories:
                for leaf in reaction.genes:
                    row = mapping_by_id.get(leaf, {field: "" for field in MAPPING_FIELDS})
                    classification = row.get("classification", "unmapped")
                    interpretation = {
                        "rbh": "Direct sequence orthology candidate; validate domain architecture, localization, reaction specificity, and Boolean role.",
                        "one_way": "Unique one-way best hit; inspect gene-model length/domain compatibility and reverse-hit competition.",
                        "ambiguous": "Near-best HX paralog set; do not collapse candidates into an isoenzyme OR without biochemical evidence.",
                        "unmapped": "Absence of a DIAMOND hit is not pathway absence; perform profile/domain and gene-model rescue.",
                    }.get(str(classification), "Manual review required.")
                    lipid_rows.append({
                        **row,
                        "lipid_category": category,
                        "model_id": audit.model_id,
                        "reaction_id": reaction.reaction_id,
                        "reaction_name": reaction.reaction_name,
                        "template_gpr": reaction.gpr,
                        "interpretation": interpretation,
                    })
    write_tsv(args.report_dir / "model_leaf_orthology.tsv", MODEL_LEAF_FIELDS, leaf_rows)
    write_tsv(args.report_dir / "lipid_leaf_audit.tsv", LIPID_FIELDS, lipid_rows)

    with args.lipid_priority.open(newline="", encoding="utf-8") as handle:
        priority_genes = list(csv.DictReader(handle, delimiter="\t"))
    mappings_by_hx: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in mappings:
        if row["best_hx_gene_id"]:
            mappings_by_hx[str(row["best_hx_gene_id"])].append(row)
    priority_rows: list[dict[str, object]] = []
    for priority in priority_genes:
        hx_gene = priority["gene_id"]
        gene_mappings = mappings_by_hx.get(hx_gene) or [{
            "aurli1_gene_id": "", "classification": "no_Aurli1_best_hit",
            "quality_tier": "no_direct_mapping", "acceptance_state": "orthology_evidence_only_not_accepted_gpr",
        }]
        for row in gene_mappings:
            uses = leaf_uses.get(str(row.get("aurli1_gene_id", "")), [])
            classification = str(row.get("classification", ""))
            if hx_gene == "A5946":
                interpretation = (
                    "Hits target the supplier 1,923-aa likely-false fusion, not the provisional 439-aa delta5DES split; "
                    "do not transfer a desaturase GPR from this whole-protein result."
                )
            elif hx_gene in {"A1592", "A1593", "A1117"}:
                interpretation = (
                    "Full-length PUFA synthase orthology supports the ORF identity, but reference-model reaction usage "
                    "and the HX PfaA/PfaB/PfaC complex rule require separate architecture-level adjudication."
                )
            elif classification == "rbh":
                interpretation = "RBH prioritizes this gene for reaction-specific curation; substrate, compartment, and Boolean role remain unaccepted."
            elif classification in {"one_way", "ambiguous"}:
                interpretation = "Non-RBH evidence requires paralog, domain, topology, and gene-model review before any GPR transfer."
            else:
                interpretation = "No Aurli1 best-hit mapping is not evidence that the lipid function is absent from HX-308."
            priority_rows.append({
                **row,
                "hx_gene_id": hx_gene,
                "priority_family": priority["priority_family"],
                "model_ids": ";".join(sorted({model for model, _ in uses})),
                "model_reaction_count": len(uses),
                "model_reaction_ids": ";".join(sorted({f"{model}:{reaction.reaction_id}" for model, reaction in uses})),
                "model_lipid_categories": ";".join(sorted({category for _, reaction in uses for category in lipid_categories(reaction)})),
                "manual_review_requirement": priority["manual_review_requirement"],
                "orthology_interpretation": interpretation,
            })
    write_tsv(args.report_dir / "priority_lipid_gene_orthology.tsv", PRIORITY_GENE_FIELDS, priority_rows)

    model_class_counts: dict[str, dict[str, int]] = {}
    for model, _ in model_specs:
        model_class_counts[model] = dict(sorted(Counter(
            str(row["classification"]) for row in leaf_rows if row["model_id"] == model
        ).items()))
    lipid_class_counts: dict[str, dict[str, int]] = {}
    for category in sorted({str(row["lipid_category"]) for row in lipid_rows}):
        unique = {
            (str(row["model_id"]), str(row["aurli1_gene_id"])): str(row["classification"])
            for row in lipid_rows if row["lipid_category"] == category
        }
        lipid_class_counts[category] = dict(sorted(Counter(unique.values()).items()))

    version = subprocess.run([str(args.diamond), "version"], check=True, capture_output=True, text=True).stdout.strip()
    source = {
        "dataset": "JGI Aurli1 GeneCatalog proteins (2012-06-18)",
        "original_database": "JGI MycoCosm Aurli1",
        "retrieval_source": "https://github.com/phylogenomic/laby_proteomics",
        "retrieval_commit": "e4d658fa225e13652f4f220af2baf9dfb1250cfa",
        "retrieval_path": "Proteomics/input_fasta/Aurli1_GeneCatalog_proteins_20120618.aa.fasta",
        "retrieval_blob": "d256f086d7583458c8b6c6c99e4fe1beb4f80ce7",
        "supporting_article": "https://doi.org/10.1371/journal.pone.0326651",
        "license_or_usage": (
            "The GitHub repository declares no license (GitHub API /license returned 404 on 2026-07-16). "
            "Treat the proteome as research evidence only; preserve JGI attribution and do not redistribute it."
        ),
        "accessed": "2026-07-16",
    }
    summary = {
        "scope": "complete-proteome Aurli1-to-HX-308 bidirectional orthology evidence for iCS1079/iCY1170_DHA GPR leaves",
        "aurli1_proteins": len(aurli_ids),
        "hx308_proteins": len(hx_ids),
        "aurli1_queries_with_hits": len(aurli_to_hx),
        "hx308_queries_with_hits": len(hx_to_aurli),
        "classification_counts_all_aurli1": dict(sorted(Counter(str(row["classification"]) for row in mappings).items())),
        "quality_counts_all_aurli1": dict(sorted(Counter(str(row["quality_tier"]) for row in mappings).items())),
        "near_best_candidate_rows": len(near_candidates),
        "model_leaf_classification_counts": model_class_counts,
        "model_reaction_orthology_status_counts": dict(sorted(reaction_status.items())),
        "lipid_unique_model_leaf_classification_counts": lipid_class_counts,
        "priority_lipid_genes": {
            "configured": len(priority_genes),
            "with_any_Aurli1_best_hit": sum(bool(mappings_by_hx.get(row["gene_id"])) for row in priority_genes),
            "with_high_coverage_RBH": sum(any(
                mapping["classification"] == "rbh" and mapping["quality_tier"] == "high_coverage"
                for mapping in mappings_by_hx.get(row["gene_id"], [])
            ) for row in priority_genes),
        },
        "diamond": {
            "version": version,
            "parameters": {"max_target_seqs": 50, "evalue": 1e-5, "sensitivity": "very-sensitive", "near_best_bitscore_ratio": args.near_best_ratio},
            "commands": commands,
            "search_executed_this_run": not args.skip_search,
            "raw_hit_rows": {"hx308_vs_aurli1": sum(len(v) for v in hx_to_aurli.values()), "aurli1_vs_hx308": sum(len(v) for v in aurli_to_hx.values())},
        },
        "source": source,
        "input_hashes": {"aurli1_fasta": sha256(args.aurli1_fasta), "hx308_fasta": sha256(args.hx_fasta)},
        "accepted_hx_gprs": 0,
        "safety_invariant": "RBH and near-best results prioritize curation but never create an accepted GPR, complex AND, isoenzyme OR, reaction specificity, or compartment assignment.",
        "outputs": {
            "all_orthology": str((args.output_dir / "aurli1_to_hx308_orthology.tsv").relative_to(ROOT)),
            "near_best_candidates": str((args.output_dir / "aurli1_near_best_hx_candidates.tsv").relative_to(ROOT)),
            "model_leaf_orthology": str((args.report_dir / "model_leaf_orthology.tsv").relative_to(ROOT)),
            "lipid_leaf_audit": str((args.report_dir / "lipid_leaf_audit.tsv").relative_to(ROOT)),
            "priority_lipid_gene_orthology": str((args.report_dir / "priority_lipid_gene_orthology.tsv").relative_to(ROOT)),
        },
    }
    (args.report_dir / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (args.report_dir / "README.md").write_text(
        "# Aurli1–HX-308 orthology evidence\n\n"
        "This report maps the complete 14,859-protein JGI Aurli1 catalog to all 9,326 supplied HX-308 proteins. "
        "Strict reciprocal best hits (RBH), one-way hits, near-best paralog sets (within 95% of the best bitscore), "
        "and unmapped proteins remain separate. RBH is a high-priority GPR candidate, not an accepted GPR.\n\n"
        "The full catalog yielded 7,910 RBH, 1,808 one-way mappings, 492 ambiguous near-best sets, and 4,649 "
        "proteins without a DIAMOND hit. Among actual reference-model leaves, iCS1079 has 938 RBH / 75 one-way / "
        "32 ambiguous / 29 unmapped, while iCY1170_DHA has 1,013 / 87 / 37 / 33, respectively.\n\n"
        "## Lipid-critical interpretation\n\n"
        "- PfaA `A1592`, PfaB `A1593`, and PfaC `A1117` each have a high-coverage RBH (`Aurli1_36775`, "
        "`Aurli1_140546`, and `Aurli1_141473`). This supports ORF identity, but the old model's Boolean usage does "
        "not represent the HX PfaA/PfaB/PfaC architecture and is not copied.\n"
        "- Type-I FAS `A3492` has a 4,148-aa/4,075-aa high-coverage RBH (`Aurli1_83486`); this does not justify "
        "inventing a second FAS subunit.\n"
        "- ELO/DES substrate specificity still requires motifs, topology, and phylogeny even where RBH exists.\n"
        "- Hits to `A5946` target the 1,923-aa likely-false fusion at low coverage, not the provisional 439-aa "
        "delta5DES split, and cannot validate its GPR.\n"
        "- TAG/lipolysis and beta-oxidation retain paralog and compartment adjudication requirements.\n\n"
        "See `priority_lipid_gene_orthology.tsv` for all 51 configured priority genes and `lipid_leaf_audit.tsv` "
        "for reaction-level lipid evidence.\n\n"
        "The source repository commit and file hash are recorded in `summary.json`. The repository does not declare "
        "a license, so the input is research evidence only and must not be redistributed.\n\n"
        "Reproduce from the existing raw alignments with:\n\n"
        "```bash\npython scripts/map_hx308_aurli1_orthologs.py --skip-search\n```\n\n"
        "Omit `--skip-search` to rebuild both DIAMOND searches.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
