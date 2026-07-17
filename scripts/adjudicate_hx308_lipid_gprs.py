#!/usr/bin/env python3
"""Create explicit per-reaction HX-308 lipid GPR decisions and evidence packets."""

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

from gsmm.gpr.lipid_manual import (  # noqa: E402
    FAS_TEMPLATE_LEAF,
    adjudicate_lipid_reaction,
    infer_carrier_and_specificity,
    in_lipid_manual_scope,
)
from gsmm.gpr.multimodel import lipid_categories, parse_sbml_templates  # noqa: E402
from gsmm.model_build.stage1 import DEPENDENCY_FIELDS, OVERRIDE_FIELDS  # noqa: E402


REPORT_FIELDS = (
    "reaction_id", "reaction_name", "lipid_categories", "compartments", "reversible",
    "reaction_equation", "mass_charge_balance", "carrier_class", "chain_double_bond_specificity",
    "template_gpr", "template_boolean_profile", "template_gene_leaves", "candidate_hx_genes",
    "candidate_evidence_bases", "aurli1_rbh_evidence", "ko_eggnog_evidence",
    "swissprot_evidence", "pfam_interpro_evidence", "topology_localization_evidence",
    "gene_model_evidence", "proposed_gpr", "acceptance_state", "evidence_grade",
    "rationale_code", "curator", "evidence_refs", "notes",
)
UNRESOLVED_FIELDS = (
    "reaction_id", "reaction_name", "lipid_categories", "proposed_gpr", "rationale_code",
    "missing_evidence", "next_resolution_action", "acceptance_state",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_interproscan_tsv(path: Path) -> list[dict[str, str]]:
    fields = (
        "gene_id", "md5", "length", "analysis", "signature_accession",
        "signature_description", "start", "stop", "score", "status", "date",
        "interpro_accession", "interpro_description", "go_terms", "pathways",
    )
    rows = []
    with path.open(newline="", encoding="utf-8") as handle:
        for values in csv.reader(handle, delimiter="\t"):
            if not values:
                continue
            if len(values) < len(fields):
                values += [""] * (len(fields) - len(values))
            rows.append(dict(zip(fields, values)))
    return rows


def safe(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]", "_", value)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def summarize_gene_evidence(
    genes: list[str],
    *,
    orthology: dict[str, list[dict[str, str]]],
    ko: dict[str, list[dict[str, str]]],
    eggnog: dict[str, dict[str, str]],
    swiss: dict[str, dict[str, str]],
    pfam: dict[str, list[dict[str, str]]],
    interpro: dict[str, list[dict[str, str]]],
    localization: dict[str, dict[str, str]],
    gene_audit: dict[str, dict[str, str]],
) -> dict[str, str]:
    def joined(parts: list[str]) -> str:
        return " | ".join(parts)

    return {
        "aurli1_rbh_evidence": joined([
            f"{gene}:" + ",".join(
                f"{row['aurli1_gene_id']}:{row['classification']}:id={row['pident']}%:qcov={row['aurli1_coverage']}%:hxcov={row['hx_coverage']}%"
                for row in orthology.get(gene, [])[:4]
            ) for gene in genes
        ]),
        "ko_eggnog_evidence": joined([
            f"{gene}:KO={','.join(sorted({row['ko_id'] for row in ko.get(gene, [])})) or '-'};"
            f"KO_status={','.join(sorted({row['evidence_status'] for row in ko.get(gene, [])})) or '-'};"
            f"eggNOG={eggnog.get(gene, {}).get('eggnog_ko_ids', '-')};"
            f"comparison={eggnog.get(gene, {}).get('comparison_class', 'missing')}"
            for gene in genes
        ]),
        "swissprot_evidence": joined([
            f"{gene}:{swiss.get(gene, {}).get('swissprot_accession', '-')}:"
            f"{swiss.get(gene, {}).get('evidence_class', '-')}:"
            f"{swiss.get(gene, {}).get('swissprot_title', '-')}" for gene in genes
        ]),
        "pfam_interpro_evidence": joined([
            f"{gene}:Pfam=" + ",".join(dict.fromkeys(
                f"{row['pfam_accession']}:{row['pfam_name']}" for row in pfam.get(gene, [])
            )) + ";InterPro=" + ",".join(list(dict.fromkeys(
                row.get("interpro_accession", "") or row.get("analysis", "")
                for row in interpro.get(gene, []) if row.get("interpro_accession", "") not in {"", "-"}
            ))[:20]) for gene in genes
        ]),
        "topology_localization_evidence": joined([
            f"{gene}:WoLF={localization.get(gene, {}).get('wolf_primary_compartment', '-')};"
            f"SP={localization.get(gene, {}).get('tmbed_signal_peptide', '-')};"
            f"TM={localization.get(gene, {}).get('tmbed_alpha_tm_count', '-')};"
            f"multipass={localization.get(gene, {}).get('tmbed_multipass', '-')}"
            for gene in genes
        ]),
        "gene_model_evidence": joined([
            f"{gene}:{gene_audit.get(gene, {}).get('classification', 'no_targeted_gene_model_audit')}:"
            f"{gene_audit.get(gene, {}).get('limitation', '-')}" for gene in genes
        ]),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, default=ROOT / "data/external/hx308/reference_models/models/iVS1191.xml")
    parser.add_argument("--candidate-ledger", type=Path, default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_gpr_candidate_ledger.tsv")
    parser.add_argument("--orthology", type=Path, default=ROOT / "data/processed/hx308/gpr/aurli1_orthology/aurli1_to_hx308_orthology.tsv")
    parser.add_argument("--ko", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_gene_ko_consensus.tsv")
    parser.add_argument("--eggnog", type=Path, default=ROOT / "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv")
    parser.add_argument("--swissprot", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv")
    parser.add_argument("--pfam", type=Path, default=ROOT / "data/processed/hx308/annotation/hx308_lipid_priority_pfam38.2.tsv")
    parser.add_argument("--interpro", type=Path, default=ROOT / "data/processed/hx308/annotation/interpro109.0/hx308_lipid_priority.tsv")
    parser.add_argument("--localization", type=Path, default=ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv")
    parser.add_argument("--gene-audit", type=Path, default=ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv")
    parser.add_argument("--priority", type=Path, default=ROOT / "config/hx308_lipid_priority_genes.tsv")
    parser.add_argument("--overrides", type=Path, default=ROOT / "config/hx308_stage1_lipid_overrides.tsv")
    parser.add_argument("--dependencies", type=Path, default=ROOT / "config/hx308_stage1_enzyme_dependencies.tsv")
    parser.add_argument("--report-dir", type=Path, default=ROOT / "reports/hx308-gpr/lipid-manual-adjudication")
    args = parser.parse_args()

    import cobra

    templates = parse_sbml_templates(args.model, "iVS1191")
    cobra_model = cobra.io.read_sbml_model(str(args.model))
    priority_genes = {row["gene_id"] for row in read_tsv(args.priority)}
    candidates_by_reaction: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(args.candidate_ledger):
        if row["template_model"] == "iVS1191":
            candidates_by_reaction[row["template_reaction_id"]].append(row)

    orthology_by_hx: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(args.orthology):
        if row["best_hx_gene_id"]:
            orthology_by_hx[row["best_hx_gene_id"]].append(row)
    ko_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(args.ko):
        ko_by_gene[row["gene_id"]].append(row)
    eggnog = {row["gene_id"]: row for row in read_tsv(args.eggnog)}
    swiss = {row["gene_id"]: row for row in read_tsv(args.swissprot)}
    localization = {row["gene_id"]: row for row in read_tsv(args.localization)}
    gene_audit = {row["gene_id"]: row for row in read_tsv(args.gene_audit)}
    pfam: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(args.pfam):
        pfam[row["gene_id"]].append(row)
    interpro: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_interproscan_tsv(args.interpro):
        interpro[row["gene_id"]].append(row)

    report_rows: list[dict[str, object]] = []
    override_rows: list[dict[str, object]] = []
    unresolved_rows: list[dict[str, object]] = []
    for reaction in templates.reactions:
        categories = lipid_categories(reaction)
        if not in_lipid_manual_scope(reaction, categories):
            continue
        verdict = adjudicate_lipid_reaction(reaction, categories)
        ledger = candidates_by_reaction.get(reaction.reaction_id, [])
        ledger_genes = sorted({
            row["hx_gene_id"] for row in ledger
            if row["hx_gene_id"] in priority_genes
            and not row["mapping_basis"].startswith("HX_KO_to_EC_candidate")
        })
        proposed_genes = re.findall(r"A\d+", verdict.proposed_gpr)
        evidence_genes = sorted(set(proposed_genes) | set(ledger_genes))
        evidence = summarize_gene_evidence(
            evidence_genes, orthology=orthology_by_hx, ko=ko_by_gene, eggnog=eggnog,
            swiss=swiss, pfam=pfam, interpro=interpro, localization=localization,
            gene_audit=gene_audit,
        )
        cobra_reaction = cobra_model.reactions.get_by_id(reaction.reaction_id)
        balance = cobra_reaction.check_mass_balance()
        balance_label = "PASS" if not balance else "FAIL:" + json.dumps(balance, sort_keys=True)
        if verdict.acceptance_state == "accepted" and balance:
            raise ValueError(f"Accepted lipid override is not mass/charge balanced: {reaction.reaction_id}: {balance}")
        equation = cobra_reaction.build_reaction_string(use_metabolite_names=False)
        carrier, specificity = infer_carrier_and_specificity(reaction, equation)
        evidence_refs = (
            f"data/external/hx308/reference_models/models/iVS1191.xml#{reaction.reaction_id};"
            "reports/hx308-gpr/lipid-manual-adjudication/per_reaction_evidence.tsv#" + reaction.reaction_id + ";"
            "config/hx308_lipid_priority_genes.tsv;reports/hx308-lipid-gene-model-audit/audit_classification.tsv;"
            "data/processed/hx308/annotation/hx308_lipid_priority_pfam38.2.tsv;"
            "data/processed/hx308/annotation/interpro109.0/hx308_lipid_priority.tsv;"
            "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv;"
            "data/processed/hx308/localization/hx308_localization_topology.tsv"
        )
        notes = {
            "A3492_full_length_single_chain_FAS_and_same_multifunctional_template_leaf": (
                "A3492 is a confirmed-complete 4,075-aa single-chain FAS with SAT, DH, AT, two ACP, KR, KS and terminal PPTase domains. "
                "This reaction is one of 35 balanced decomposed reactions assigned to the same iVS multifunctional FAS leaf; no alpha/beta partner is invented."
            ),
            "A4585_curated_PPTase_with_matching_domains_and_separate_activation_chemistry": (
                "A4585 has curated near-neighbour PPTase homology, K06133 exact eggNOG concordance, AASDHPPT_N+ACPS domains, and no TM/SP. "
                "AUR1141 is the balanced apo-ACP to holo-ACP activation reaction; A4585 is not appended to PfaABC product GPRs."
            ),
            "PfaABC_processive_complex_independently_reconstructed_system_gate": (
                "These 78 reactions are a computational decomposition of one processive PfaABC synthase, not 78 independent enzymes. "
                "A1592/PfaA, A1593/PfaB and A1117/PfaC are independently supported by curated near-neighbour full-length homology, Aurli RBH, locus/domain architecture and gene-model audit. "
                "The three-leaf AND is therefore a system-level knockout gate on every decomposed step; it does not assign KS/KR/DH/isomerase/ER/transferase/hydrolase activity to a particular subunit. "
                "A4585 is deliberately excluded and remains only on AUR1141 holo-ACP activation. The A1593/A1117 extended aliases remain metadata pending read validation."
            ),
            "A5946_parent_is_false_fusion_risk_and_eggNOG_disjoint_conflict": (
                "Only frozen parent A5946 may be an SBML leaf; the 439-aa split remains metadata alias. The supplier 1,923-aa model is a likely false fusion and eggNOG KO is disjoint, so delta5 reactions remain unresolved."
            ),
        }.get(verdict.rationale_code, "Reaction-specific substrate, chain/double-bond, carrier, compartment, paralog and gene-model evidence is insufficient for acceptance.")
        curator = "Codex_lipid_evidence_review_pending_owner"
        override_rows.append({
            "override_id": f"LIPID_{safe(reaction.reaction_id)}",
            "reaction_id": reaction.reaction_id,
            "accepted_gpr": verdict.proposed_gpr,
            "acceptance_state": verdict.acceptance_state,
            "evidence_grade": verdict.evidence_grade,
            "override_type": verdict.override_type,
            "traceable_alias_ids": verdict.traceable_alias_ids,
            "evidence_refs": evidence_refs,
            "curator": curator if verdict.acceptance_state == "accepted" else "",
            "notes": notes,
        })
        report_rows.append({
            "reaction_id": reaction.reaction_id,
            "reaction_name": reaction.reaction_name,
            "lipid_categories": ";".join(categories),
            "compartments": ";".join(reaction.compartments),
            "reversible": str(reaction.reversible).lower(),
            "reaction_equation": equation,
            "mass_charge_balance": balance_label,
            "carrier_class": carrier,
            "chain_double_bond_specificity": specificity,
            "template_gpr": reaction.gpr,
            "template_boolean_profile": reaction.boolean_profile,
            "template_gene_leaves": ";".join(reaction.genes),
            "candidate_hx_genes": ";".join(evidence_genes),
            "candidate_evidence_bases": ";".join(sorted({row["mapping_basis"] for row in ledger if row["hx_gene_id"] in evidence_genes})),
            **evidence,
            "proposed_gpr": verdict.proposed_gpr,
            "acceptance_state": verdict.acceptance_state,
            "evidence_grade": verdict.evidence_grade,
            "rationale_code": verdict.rationale_code,
            "curator": curator if verdict.acceptance_state == "accepted" else "",
            "evidence_refs": evidence_refs,
            "notes": notes,
        })
        if verdict.acceptance_state != "accepted":
            action = {
                "PUFA_synthase": "Validate Pfa domain-to-step mapping or replace the detailed mechanism with one balanced, non-parallel product-level formulation.",
                "ELO": "Build substrate-specific ELO phylogeny and validate chain/double-bond preference plus ER topology.",
                "DES": "Resolve regioselectivity with curated phylogeny, histidine boxes, Cyt-b5, topology and gene-model validation.",
                "TAG": "Resolve DGAT/PDAT/acyl donor and sn-position or lipase substrate experimentally/phylogenetically.",
                "PL": "Resolve headgroup, acyl position, donor and membrane compartment for each enzyme.",
                "lipolysis": "Demonstrate catalytic family, bond hydrolysed, lipid class and localization.",
                "beta_oxidation": "Separate mitochondrial and peroxisomal paralogs; resolve targeting, electron acceptor and chain range.",
            }.get(next(iter(categories), ""), "Obtain reaction-specific functional and compartment evidence.")
            unresolved_rows.append({
                "reaction_id": reaction.reaction_id,
                "reaction_name": reaction.reaction_name,
                "lipid_categories": ";".join(categories),
                "proposed_gpr": verdict.proposed_gpr,
                "rationale_code": verdict.rationale_code,
                "missing_evidence": notes,
                "next_resolution_action": action,
                "acceptance_state": verdict.acceptance_state,
            })

    override_rows.sort(key=lambda row: str(row["reaction_id"]))
    report_rows.sort(key=lambda row: str(row["reaction_id"]))
    unresolved_rows.sort(key=lambda row: str(row["reaction_id"]))
    dependency_rows = [{
        "dependency_id": "DEP_PFA_PPTASE_A4585_HOLO_ACP",
        "reaction_id": "AUR1141",
        "gene_id": "A4585",
        "dependency_type": "independent_holo_ACP_activation_not_PfaABC_AND_leaf",
        "acceptance_state": "accepted",
        "evidence_grade": "A_curated",
        "evidence_refs": (
            "config/hx308_lipid_priority_genes.tsv#A4585;"
            "data/processed/hx308/annotation/hx308_lipid_priority_pfam38.2.tsv#A4585;"
            "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv#A4585;"
            "reports/hx308-metabolic-annotation/eggnog_ko_comparison.tsv#A4585;"
            "reports/hx308-gpr/lipid-manual-adjudication/per_reaction_evidence.tsv#AUR1141"
        ),
        "curator": "Codex_lipid_evidence_review_pending_owner",
        "notes": "A4585 catalyses the separate balanced holo-ACP activation reaction AUR1141. It is never appended as a fourth AND leaf to PfaA/PfaB/PfaC product logic.",
    }]
    write_tsv(args.overrides, OVERRIDE_FIELDS, override_rows)
    write_tsv(args.dependencies, DEPENDENCY_FIELDS, dependency_rows)
    write_tsv(args.report_dir / "per_reaction_evidence.tsv", REPORT_FIELDS, report_rows)
    write_tsv(args.report_dir / "unresolved_lipid_gprs.tsv", UNRESOLVED_FIELDS, unresolved_rows)

    accepted = [row for row in override_rows if row["acceptance_state"] == "accepted"]
    summary = {
        "scope": "per-reaction manual lipid GPR adjudication on iVS1191 scaffold reactions",
        "reactions_reviewed": len(report_rows),
        "accepted_overrides": len(accepted),
        "accepted_by_type": dict(sorted(Counter(str(row["override_type"]) for row in accepted).items())),
        "unresolved_reactions": len(unresolved_rows),
        "mass_charge_balanced_accepted_reactions": sum(
            row["mass_charge_balance"] == "PASS" for row in report_rows if row["acceptance_state"] == "accepted"
        ),
        "pufa_processive_mechanism_reactions_system_gated": sum(
            "PUFA_synthase" in row["lipid_categories"] and row["acceptance_state"] == "accepted"
            for row in report_rows
        ),
        "delta5_reactions_unresolved": sum(row["reaction_id"] in {"AUR1177", "AUR1178"} for row in unresolved_rows),
        "accepted_dependency_count": len(dependency_rows),
        "pfa_representation_decision": (
            "Treat all 78 detailed iVS PUFA reactions as a computational decomposition of one processive synthase and apply "
            "A1592 and A1593 and A1117 as a system-level knockout gate to each step. This does not assign individual domains "
            "to elementary reactions. A4585 is excluded from all 78 GPRs and accepted only on AUR1141 holo-ACP activation. "
            "No lumped parallel bypass is added."
        ),
        "fas_representation_decision": (
            "Assign A3492 alone to every balanced decomposed reaction carried by the same iVS multifunctional FAS leaf T66004311.1; do not invent alpha/beta subunits."
        ),
        "delta5_representation_decision": (
            "AUR1177/AUR1178 remain unresolved. Only parent A5946 may later be used as an SBML leaf; the split candidate remains a traceable metadata alias."
        ),
        "owner_review_requirement": "Accepted overrides are draft-builder eligible but remain pending project-owner and independent review.",
        "union_build_status": "not_run_waiting_for_expanded_non_lipid_decision_ledger",
        "input_hashes": {
            "iVS1191": sha256(args.model),
            "candidate_ledger": sha256(args.candidate_ledger),
            "Aurli1_orthology": sha256(args.orthology),
            "KO_consensus": sha256(args.ko),
            "eggNOG_KO_comparison": sha256(args.eggnog),
            "SwissProt": sha256(args.swissprot),
            "Pfam": sha256(args.pfam),
            "InterProScan": sha256(args.interpro),
            "localization": sha256(args.localization),
            "gene_model_audit": sha256(args.gene_audit),
        },
        "outputs": {
            "lipid_overrides": str(args.overrides.relative_to(ROOT)),
            "enzyme_dependencies": str(args.dependencies.relative_to(ROOT)),
            "per_reaction_evidence": str((args.report_dir / "per_reaction_evidence.tsv").relative_to(ROOT)),
            "unresolved": str((args.report_dir / "unresolved_lipid_gprs.tsv").relative_to(ROOT)),
        },
    }
    args.report_dir.mkdir(parents=True, exist_ok=True)
    (args.report_dir / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (args.report_dir / "README.md").write_text(
        "# HX-308 lipid GPR manual adjudication\n\n"
        f"Reviewed {len(report_rows)} iVS1191 lipid-scope reactions individually. {len(accepted)} overrides are "
        f"draft-builder eligible and {len(unresolved_rows)} remain unresolved. Accepted does not mean release approved; "
        "all accepted rows retain `Codex_lipid_evidence_review_pending_owner`.\n\n"
        "A3492 alone is assigned to the 35 balanced decomposed reactions carried by the same multifunctional iVS FAS leaf. "
        "The 78 PUFA steps are treated as the computational decomposition of one processive complex and receive "
        "`A1592 and A1593 and A1117` as a system-level knockout gate, without claiming individual domain-to-step attribution. "
        "A4585 is assigned only to the separate balanced holo-ACP activation reaction AUR1141/dependency and is absent from "
        "all 78 Pfa GPRs. No parallel lumped bypass is created. AUR1177/AUR1178 retain parent A5946 only as an unresolved proposal, "
        "with the split sequence kept outside the SBML gene namespace.\n\n"
        "ELO/DES/TAG/PL/lipolysis/beta-oxidation reactions lacking substrate or organelle specificity remain unresolved. "
        "The combined non-lipid+lipid model build is intentionally deferred until the expanded non-lipid decision ledger is ready.\n",
        encoding="utf-8",
    )
    (args.report_dir / "pufa_representation_decision.md").write_text(
        "# PUFA synthase representation decision\n\n"
        "## Current Stage-1 choice\n\n"
        "All 78 iVS1191 detailed PUFA mechanism reactions are retained as a computational decomposition of one processive "
        "PfaABC synthase. Each receives `A1592 and A1593 and A1117` as a system-level knockout gate. This is supported "
        "independently of the old template gene names by curated near-neighbour full-length homology, Aurli RBH, the HX locus/domain "
        "architecture and targeted gene-model audit. The rule means that disrupting any core Pfa subunit disables the processive "
        "system; it does not claim which subunit/domain directly catalyses each elementary step.\n\n"
        "A4585 is represented only by the separate, balanced apo-ACP to holo-ACP activation reaction `AUR1141` and "
        "its dependency metadata. It is not a fourth product-level AND subunit.\n\n"
        "A1593 and A1117 use the frozen parent gene IDs; their extended candidate sequences remain traceable metadata aliases "
        "pending read/transcript validation and do not enter the SBML gene namespace.\n\n"
        "## Future lumped alternative\n\n"
        "A product-level DHA/EPA/DPA formulation may be added only after deriving a net reaction from verified branch "
        "stoichiometry, checking atom/charge and NADPH/CO2/water accounting, and deciding which ACP state is catalytic. "
        "The model must then use an exclusive representation mode: either the validated detailed mechanism or the lumped "
        "product reactions. The lumped reactions must not be active in parallel with the 78 detailed steps, because that "
        "would duplicate PUFA flux and create a bypass. No lumped reaction is added in this change.\n\n"
        "## Evidence required to upgrade the system-level gate to domain-specific elementary-step attribution\n\n"
        "The current 78 system-level GPRs already provide correct PfaABC knockout gating for the processive pathway. "
        "Upgrading any step to claim a particular subunit/domain directly catalyses it requires read/transcript validation "
        "of the extended A1593 and A1117 gene models; "
        "active-site/domain mapping that assigns KS, KR, DH/isomerase, ER, transferase and product-release activities to "
        "specific Pfa subunits; validation of ACP intermediate structures and branch stereochemistry; and either curated "
        "near-neighbour biochemistry/genetic perturbation or HX-specific experimental support. A balanced net reaction "
        "would additionally require verified NADPH, CO2, water, ACP-state and product-release stoichiometry.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
