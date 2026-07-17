#!/usr/bin/env python3
"""Build executable transport and incomplete-complex GPR review queues."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import cobra

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.multireference_union import read_fasta, read_tsv, write_tsv  # noqa: E402


TRANSPORT_FIELDS = (
    "gene_id", "tcids", "tc_descriptions", "transport_family_mechanism",
    "tmbed_any_tm", "tmbed_multipass", "tmbed_alpha_tm_count",
    "wolf_primary_compartment", "already_in_full_model_gpr", "triage_state",
    "next_action", "automatic_gpr_action",
)

COMPLEX_FIELDS = (
    "reaction_cluster_id", "template_model", "template_reaction_id",
    "template_gpr", "mapped_template_leaves", "missing_template_leaves",
    "candidate_gene_ids", "gpr_completeness", "review_status", "next_action",
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model", type=Path,
        default=ROOT / "data/processed/hx308/model/stage1_multireference_union/iHX308_GEM_v0_1_simulation_ready_draft.xml",
    )
    parser.add_argument(
        "--output", type=Path,
        default=ROOT / "reports/hx308-gpr/transport-complex-completion",
    )
    args = parser.parse_args()
    model = cobra.io.read_sbml_model(args.model)
    model_genes = {gene.id for gene in model.genes}
    transport = read_tsv(ROOT / "data/processed/hx308/reaction_mapping/hx308_full_transport_candidates.tsv")
    localization = {
        row["gene_id"]: row
        for row in read_tsv(ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv")
    }
    transport_rows = []
    priority_genes = []
    for row in transport:
        gene_id = row["gene_id"]
        loc = localization[gene_id]
        present = gene_id in model_genes
        topology = loc["tmbed_any_tm"] == "true"
        if present:
            state = "already_represented_in_full_model_GPR"
            action = "cross-check_TranSyT_substrate_membrane_coupling_against_existing_rules"
        elif topology:
            state = "priority_local_TranSyT_candidate"
            action = "run_local_TranSyT_then_require_controlled_substrate+membrane+coupling+balanced_reaction"
            priority_genes.append(gene_id)
        elif row["transport_family_mechanism"].startswith("primary_active_transporter"):
            state = "complex_subunit_or_soluble_ATPase_review"
            action = "resolve_permease_and_ATPase_subunits_before_AND_GPR;do_not_require_TM_on_every_subunit"
        elif "accessory_transport_factor" in row["transport_family_mechanism"]:
            state = "accessory_not_a_transport_reaction_GPR"
            action = "retain_annotation_only_unless_stable_complex_stoichiometry_is_supported"
        else:
            state = "topology_conflict_or_nonmembrane_hit_review"
            action = "review_gene_model_and_TCDB_orthology_before_transport_assignment"
        transport_rows.append({
            "gene_id": gene_id,
            "tcids": row["tcids"],
            "tc_descriptions": row["tc_descriptions"],
            "transport_family_mechanism": row["transport_family_mechanism"],
            "tmbed_any_tm": loc["tmbed_any_tm"],
            "tmbed_multipass": loc["tmbed_multipass"],
            "tmbed_alpha_tm_count": loc["tmbed_alpha_tm_count"],
            "wolf_primary_compartment": loc["wolf_primary_compartment"],
            "already_in_full_model_gpr": str(present).lower(),
            "triage_state": state,
            "next_action": action,
            "automatic_gpr_action": "none_candidate_queue_only",
        })

    high_recall = read_tsv(ROOT / "data/processed/hx308/gpr/high_recall_template_gpr_ledger_orthofinder.tsv")
    candidate_ledger = read_tsv(ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv")
    candidates_by_member: dict[tuple[str, str], set[str]] = {}
    for row in candidate_ledger:
        key = (row["template_model"], row["template_reaction_id"])
        candidates_by_member.setdefault(key, set())
        if row["hx_gene_id"] and row["hx_gene_id"] != "A6800":
            candidates_by_member[key].add(row["hx_gene_id"])
    complex_rows = []
    for row in high_recall:
        if row["gpr_completeness"] != "incomplete_GPR":
            continue
        key = (row["template_model"], row["template_reaction_id"])
        complex_rows.append({
            "reaction_cluster_id": row["reaction_cluster_id"],
            "template_model": row["template_model"],
            "template_reaction_id": row["template_reaction_id"],
            "template_gpr": row["template_gpr"],
            "mapped_template_leaves": row["mapped_template_leaves"],
            "missing_template_leaves": row["missing_template_leaves"],
            "candidate_gene_ids": ";".join(sorted(candidates_by_member.get(key, set()))),
            "gpr_completeness": row["gpr_completeness"],
            "review_status": row["review_status"],
            "next_action": "orthology_to_each_required_leaf+ComplexPortal_or_KEGG_module_support;never_OR_missing_AND_subunit",
        })

    args.output.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output / "transport_candidate_triage.tsv", TRANSPORT_FIELDS, transport_rows)
    write_tsv(args.output / "incomplete_complex_queue.tsv", COMPLEX_FIELDS, complex_rows)
    sequences = read_fasta(ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep")
    fasta_path = args.output / "transyt_priority_candidates.faa"
    fasta_path.write_text(
        "".join(f">{gene_id}\n{sequences[gene_id]}\n" for gene_id in sorted(set(priority_genes))),
        encoding="utf-8",
    )
    transyt_checkout = ROOT / "data/external/hx308/software/transyt"
    transyt_commit = ""
    head = transyt_checkout / ".git/refs/heads/master"
    if not head.exists():
        head = transyt_checkout / ".git/refs/heads/main"
    if head.exists():
        transyt_commit = head.read_text(encoding="utf-8").strip()
    summary = {
        "model": args.model.as_posix(),
        "model_sha256": hashlib.sha256(args.model.read_bytes()).hexdigest(),
        "tcdb_exact_accession_candidates": len(transport_rows),
        "tcdb_genes_already_in_full_model_gpr": sum(row["already_in_full_model_gpr"] == "true" for row in transport_rows),
        "tcdb_genes_not_in_full_model_gpr": sum(row["already_in_full_model_gpr"] == "false" for row in transport_rows),
        "tcdb_with_tmbed_topology": sum(row["tmbed_any_tm"] == "true" for row in transport_rows),
        "priority_local_TranSyT_candidates": len(set(priority_genes)),
        "transport_new_GPRs_automatically_accepted": 0,
        "transport_triage_counts": dict(sorted(Counter(row["triage_state"] for row in transport_rows).items())),
        "incomplete_complex_template_records": len(complex_rows),
        "incomplete_complex_clusters": len({row["reaction_cluster_id"] for row in complex_rows}),
        "complex_new_GPRs_automatically_accepted": 0,
        "transyt_checkout": {
            "path": transyt_checkout.as_posix(),
            "commit": transyt_commit,
            "execution_status": "checkout_ready_but_local_runner_requires_Maven11_and_server_dependencies;no_external_sequence_upload_authorized",
        },
        "policy": "Candidate generation is high recall; substrate-, membrane-, coupling-, compartment- and Boolean-specific evidence is required before a transport/complex GPR becomes simulation-active.",
    }
    (args.output / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
