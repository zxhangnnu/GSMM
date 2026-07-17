#!/usr/bin/env python3
"""Generate an auditable iVS1191-to-HX-308 GPR candidate ledger.

Shared KO evidence preserves the reference Boolean structure only as a template.
No row produced by this script is an accepted HX-308 GPR without independent
sequence/domain, localization and reaction-chemistry adjudication.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

import cobra

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.gpr.template_mapping import (  # noqa: E402
    expand_template_gpr_candidate,
    hx_candidates_for_template_gene,
    reaction_template_status,
    read_hx_ko_consensus,
    read_template_gene_workbook,
    template_gene_kos,
)


LEDGER_FIELDS = [
    "template_model", "template_reaction_id", "template_reaction_name",
    "template_reaction_compartments", "template_reaction_kegg_ids",
    "template_reaction_ec_numbers", "template_gpr", "template_gpr_has_and",
    "template_gpr_has_or", "template_gene_id", "template_gene_name",
    "template_gene_ko_ids", "template_gene_localization", "template_gene_comment",
    "hx_gene_id", "hx_ko_id", "hx_ko_sources", "hx_ko_evidence_status",
    "hx_lipid_priority", "mapping_basis", "mapping_state", "acceptance_state",
]

REACTION_FIELDS = [
    "template_model", "template_reaction_id", "template_reaction_name",
    "template_reaction_compartments", "template_reaction_kegg_ids",
    "template_reaction_ec_numbers", "template_gpr", "hx_template_expanded_gpr",
    "template_gene_count", "mapped_template_gene_count", "unmapped_template_gene_count",
    "candidate_hx_gene_count", "candidate_hx_genes", "mapping_state",
    "acceptance_state",
]


def annotation_values(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, (list, tuple, set)):
        return ";".join(sorted(str(item) for item in value))
    return str(value)


def read_priority_genes(path: Path | None) -> set[str]:
    if path is None:
        return set()
    with path.open(newline="", encoding="utf-8") as handle:
        return {row["gene_id"] for row in csv.DictReader(handle, delimiter="\t")}


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--template-model-id", default="iVS1191")
    parser.add_argument("--gene-workbook", type=Path, required=True)
    parser.add_argument("--hx-ko-consensus", type=Path, required=True)
    parser.add_argument("--lipid-priority", type=Path)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--reaction-summary", type=Path, required=True)
    parser.add_argument("--summary-json", type=Path, required=True)
    args = parser.parse_args()

    model = cobra.io.read_sbml_model(str(args.model))
    template_records = read_template_gene_workbook(args.gene_workbook)
    hx_by_ko, _ = read_hx_ko_consensus(args.hx_ko_consensus)
    lipid_priority = read_priority_genes(args.lipid_priority)

    ledger_rows: list[dict[str, object]] = []
    reaction_rows: list[dict[str, object]] = []
    status_counts: Counter[str] = Counter()
    mapped_template_genes: set[str] = set()
    unmapped_template_genes: set[str] = set()
    candidate_hx_genes: set[str] = set()

    for reaction in model.reactions:
        rule = reaction.gene_reaction_rule
        template_genes = {gene.id for gene in reaction.genes}
        candidates_by_gene = {
            gene: hx_candidates_for_template_gene(gene, template_records, hx_by_ko)
            for gene in template_genes
        }
        mapped = {gene for gene, candidates in candidates_by_gene.items() if candidates}
        mapped_template_genes.update(mapped)
        unmapped_template_genes.update(template_genes - mapped)
        hx_genes = {
            row["hx_gene_id"]
            for candidates in candidates_by_gene.values()
            for row in candidates
        }
        candidate_hx_genes.update(hx_genes)
        state = reaction_template_status(template_genes, mapped)
        status_counts[state] += 1
        common = {
            "template_model": args.template_model_id,
            "template_reaction_id": reaction.id,
            "template_reaction_name": reaction.name,
            "template_reaction_compartments": ";".join(sorted(reaction.compartments)),
            "template_reaction_kegg_ids": annotation_values(reaction.annotation.get("kegg.reaction")),
            "template_reaction_ec_numbers": annotation_values(reaction.annotation.get("ec-code")),
            "template_gpr": rule,
        }
        reaction_rows.append({
            **common,
            "hx_template_expanded_gpr": expand_template_gpr_candidate(rule, template_genes, candidates_by_gene) if rule else "",
            "template_gene_count": len(template_genes),
            "mapped_template_gene_count": len(mapped),
            "unmapped_template_gene_count": len(template_genes - mapped),
            "candidate_hx_gene_count": len(hx_genes),
            "candidate_hx_genes": ";".join(sorted(hx_genes)),
            "mapping_state": state,
            "acceptance_state": "candidate_only_not_an_accepted_hx_gpr",
        })
        for template_gene in sorted(template_genes):
            record = template_records.get(template_gene, {})
            candidates = candidates_by_gene[template_gene]
            base = {
                **common,
                "template_gpr_has_and": str(" and " in rule).lower(),
                "template_gpr_has_or": str(" or " in rule).lower(),
                "template_gene_id": template_gene,
                "template_gene_name": record.get("KEGG name", ""),
                "template_gene_ko_ids": ";".join(sorted(template_gene_kos(record))),
                "template_gene_localization": record.get("Localization model", ""),
                "template_gene_comment": record.get("Comments", ""),
                "mapping_state": "mapped_KO_candidate" if candidates else "unresolved_template_gene",
                "acceptance_state": "requires_sequence_domain_localization_and_chemistry_adjudication",
            }
            if candidates:
                for candidate in candidates:
                    ledger_rows.append({
                        **base,
                        **candidate,
                        "hx_lipid_priority": str(candidate["hx_gene_id"] in lipid_priority).lower(),
                    })
            else:
                ledger_rows.append({
                    **base,
                    "hx_gene_id": "",
                    "hx_ko_id": "",
                    "hx_ko_sources": "",
                    "hx_ko_evidence_status": "",
                    "hx_lipid_priority": "false",
                    "mapping_basis": "no_shared_KO_candidate",
                })

    write_tsv(args.ledger, LEDGER_FIELDS, ledger_rows)
    write_tsv(args.reaction_summary, REACTION_FIELDS, reaction_rows)
    summary = {
        "template_model": args.template_model_id,
        "template_reactions": len(model.reactions),
        "template_genes": len(model.genes),
        "author_workbook_genes": len(template_records),
        "reaction_mapping_states": dict(sorted(status_counts.items())),
        "mapped_template_genes": len(mapped_template_genes),
        "unmapped_template_genes": len(unmapped_template_genes),
        "unique_hx_candidate_genes": len(candidate_hx_genes),
        "ledger_rows": len(ledger_rows),
        "accepted_hx_gprs": 0,
        "interpretation": (
            "KO-expanded reference Boolean rules are candidate templates only; paralogs, complexes, "
            "localization, domains, reaction chemistry and gene-model integrity remain to be adjudicated."
        ),
    }
    args.summary_json.parent.mkdir(parents=True, exist_ok=True)
    args.summary_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
