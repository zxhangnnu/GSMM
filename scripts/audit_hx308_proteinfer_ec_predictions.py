#!/usr/bin/env python3
"""Convert ProteInfer EC calls into conservative HX-308 draft GPR evidence."""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EC_FIELDS = (
    "gene_id", "prediction_method", "predicted_ec", "prediction_score", "kegg_reaction_id",
    "reaction_scope", "chemistry_support", "existing_reaction_gene",
    "ko_ec_concordant", "interpro_catalytic_support", "confidence_0_4",
    "review_status", "gpr_action", "proposed_gpr_addition", "reason",
)
GPR_FIELDS = (
    "kegg_reaction_id", "model_reaction_id", "existing_gpr",
    "additional_gene_ids", "proposed_gpr", "confidence_0_4",
    "review_status", "simulation_active", "reason",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [
            {key: (value or "").strip() for key, value in row.items()}
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def split_values(value: str) -> list[str]:
    return sorted({item.strip() for item in re.split(r"[;|]", value) if item.strip()})


def normalize_ec(value: str) -> str:
    value = value.strip().removeprefix("EC:")
    return value if re.fullmatch(r"\d+\.\d+\.\d+\.(?:\d+|-)", value) else ""


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--method", default="ProteInfer")
    parser.add_argument(
        "--output-directory", type=Path,
        default=ROOT / "reports/hx308-enzyme-function-prediction/proteinfer",
    )
    args = parser.parse_args()

    draft_rows = read_tsv(
        ROOT / "data/processed/hx308/model/conventional_external_draft/reaction_ledger.tsv"
    )
    draft_by_kegg = {row["kegg_reaction_id"]: row for row in draft_rows}
    external_kegg = set(draft_by_kegg)
    template_kegg = {
        item for row in read_tsv(
            ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv"
        ) for item in split_values(row.get("kegg_reaction_ids", ""))
    }
    interpro = {
        row["gene_id"]: row for row in read_tsv(
            ROOT / "data/processed/hx308/annotation/interpro109.0/hx308_all_proteins_gene_evidence.tsv"
        )
    }
    known_gene_ec: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(
        ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv"
    ):
        known_gene_ec[row["gene_id"]].update(
            normalize_ec(item) for item in split_values(row.get("ec_numbers", ""))
            if normalize_ec(item)
        )

    rhea_ec: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(
        ROOT / "data/external/hx308/reaction-resources/rhea/141/rhea2ec.tsv"
    ):
        ec = normalize_ec(row["ID"])
        if ec:
            rhea_ec[row["MASTER_ID"]].add(ec)
    rhea_kegg: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(
        ROOT / "data/external/hx308/reaction-resources/rhea/141/rhea2kegg_reaction.tsv"
    ):
        rhea_kegg[row["MASTER_ID"]].add(row["ID"])
    ec_to_kegg: dict[str, set[str]] = defaultdict(set)
    for master_id, ecs in rhea_ec.items():
        for ec in ecs:
            ec_to_kegg[ec].update(rhea_kegg.get(master_id, set()))

    predictions = []
    for row in read_tsv(args.predictions):
        label = row.get("predicted_label", row.get("label", ""))
        ec = normalize_ec(label)
        if not ec:
            continue
        gene = row.get("sequence_name", row.get("gene_id", ""))
        try:
            score = float(row.get("confidence", "0"))
        except ValueError:
            score = 0.0
        predictions.append((gene, ec, score))

    evidence_rows: list[dict[str, object]] = []
    additions: dict[str, set[str]] = defaultdict(set)
    for gene, ec, score in sorted(predictions):
        matches = sorted(ec_to_kegg.get(ec, set())) or [""]
        for kegg_id in matches:
            if kegg_id in template_kegg:
                scope = "three_reference_represented"
            elif kegg_id in external_kegg:
                scope = "conventional_981_external"
            elif kegg_id:
                scope = "new_reference_external_Rhea_KEGG_candidate"
            else:
                scope = "EC_without_Rhea_KEGG_crosswalk"
            draft = draft_by_kegg.get(kegg_id, {})
            chemistry = (
                "balanced_computable" if draft.get("mass_balance_status") == "balanced"
                and (draft.get("model_reaction_id") or draft.get("duplicate_of"))
                else "Rhea_EC_cross_reference" if kegg_id else "unresolved"
            )
            existing = gene in split_values(draft.get("candidate_gene_ids", ""))
            ko_match = ec in known_gene_ec.get(gene, set())
            ip_match = interpro.get(gene, {}).get("interpro_catalytic_candidate") == "true"
            convergent = ko_match or (ip_match and chemistry == "balanced_computable")
            grade = 2 if convergent else 1
            if (
                grade == 2 and scope == "conventional_981_external"
                and chemistry == "balanced_computable" and not existing
            ):
                action = "add_draft_isoenzyme_OR_candidate"
                additions[kegg_id].add(gene)
            elif existing and grade == 2:
                action = "upgrade_existing_draft_gene_evidence"
            else:
                action = "candidate_only_no_GPR_mutation"
            evidence_rows.append({
                "gene_id": gene,
                "predicted_ec": ec,
                "prediction_method": args.method,
                "prediction_score": f"{score:.8g}",
                "kegg_reaction_id": kegg_id,
                "reaction_scope": scope,
                "chemistry_support": chemistry,
                "existing_reaction_gene": str(existing).lower(),
                "ko_ec_concordant": str(ko_match).lower(),
                "interpro_catalytic_support": str(ip_match).lower(),
                "confidence_0_4": grade,
                "review_status": "draft_supported" if grade == 2 else "ML_only_candidate",
                "gpr_action": action,
                "proposed_gpr_addition": gene if action.startswith("add_draft") else "",
                "reason": (
                    f"{args.method}_plus_existing_KO_EC" if ko_match else
                    f"{args.method}_plus_InterPro_catalytic_plus_balanced_chemistry"
                    if grade == 2 else f"{args.method}_only_no_independent_convergence"
                ),
            })

    gpr_rows = []
    for kegg_id, genes in sorted(additions.items()):
        draft = draft_by_kegg[kegg_id]
        existing_gpr = draft["proposed_gpr"]
        all_genes = sorted(set(split_values(existing_gpr.replace(" or ", ";"))) | genes)
        proposed = " or ".join(all_genes)
        gpr_rows.append({
            "kegg_reaction_id": kegg_id,
            "model_reaction_id": draft["model_reaction_id"],
            "existing_gpr": existing_gpr,
            "additional_gene_ids": ";".join(sorted(genes)),
            "proposed_gpr": proposed,
            "confidence_0_4": 2,
            "review_status": "draft_GPR_increment_pending_union_rebuild",
            "simulation_active": draft["simulation_active"],
            "reason": f"{args.method}_EC_converges_with_InterPro_or_KO_and_balanced_chemistry",
        })

    out = args.output_directory
    write_tsv(out / "ec_reaction_evidence.tsv", EC_FIELDS, evidence_rows)
    write_tsv(out / "gpr_increment_patch.tsv", GPR_FIELDS, gpr_rows)
    summary = {
        "input_protein_predictions": len({gene for gene, _, _ in predictions}),
        "input_EC_calls": len(predictions),
        "evidence_rows_after_Rhea_KEGG_expansion": len(evidence_rows),
        "confidence_2_rows": sum(row["confidence_0_4"] == 2 for row in evidence_rows),
        "ML_only_confidence_1_rows": sum(row["confidence_0_4"] == 1 for row in evidence_rows),
        "new_reference_external_reaction_candidates": len({
            row["kegg_reaction_id"] for row in evidence_rows
            if row["reaction_scope"] == "new_reference_external_Rhea_KEGG_candidate"
        }),
        "existing_external_reactions_with_GPR_increment": len(gpr_rows),
        "new_genes_added_to_external_draft_GPR_candidates": len({
            gene for genes in additions.values() for gene in genes
        }),
        "GPR_increment_gene_reaction_pairs": sum(len(genes) for genes in additions.values()),
        "reaction_scope_counts": dict(sorted(Counter(
            row["reaction_scope"] for row in evidence_rows
        ).items())),
        "policy": {
            "ML_only_is_confidence_1": True,
            "confidence_2_requires_KO_EC_or_InterPro_plus_balanced_chemistry": True,
            "ML_only_does_not_mutate_GPR": True,
            "increment_patch_is_OR_isoenzyme_proposal_not_final_curated_GPR": True,
        },
    }
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
