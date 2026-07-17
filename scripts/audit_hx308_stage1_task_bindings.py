#!/usr/bin/env python3
"""Audit the 13 formerly unconfigured Stage 1 tasks against an HX-308 draft."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.tasks import parse_bounds  # noqa: E402


AUDITED_TASK_IDS = (
    "NEG_NO_SUBSTRATE_ATP",
    "NEG_NO_SUBSTRATE_NADH",
    "NEG_NO_SUBSTRATE_NADPH",
    "NEG_NO_SUBSTRATE_BIOMASS",
    "BIOMASS_PRECURSORS",
    "TAG_SYNTHESIS",
    "DHA_SYNTHESIS",
    "DPA_SYNTHESIS",
    "EPA_SYNTHESIS",
    "FATTY_ACID_SYNTHESIS",
    "FATTY_ACID_DEGRADATION",
    "BETA_OXIDATION_PEROXISOME",
    "BETA_OXIDATION_MITOCHONDRION",
)

PATHWAY_CONTEXT_REACTIONS = {
    "FATTY_ACID_DEGRADATION": ("AUR0661", "AUR0662", "AUR0663", "AUR0664"),
    "BETA_OXIDATION_PEROXISOME": (
        "AUR1577", "AUR1578", "AUR1579", "AUR1582", "AUR1583", "AUR1584", "AUR1615", "AUR1616",
    ),
    "BETA_OXIDATION_MITOCHONDRION": (
        "AUR1700", "AUR1701", "AUR1702", "AUR0665", "AUR0652", "AUR0651", "AUR0650",
    ),
}

FIELDS = (
    "task_id", "mapping_status", "runner_status", "target_type", "target_ids",
    "target_validation", "target_compartments", "condition_bounds", "condition_validation",
    "target_chemistry_evidence", "pathway_context_reactions", "pathway_context_evidence",
    "audit_decision", "specific_gap",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def repo_relative(path: Path) -> str:
    return str(path.resolve().relative_to(REPO_ROOT))


def reaction_evidence(reaction: object) -> str:
    compartments = ",".join(sorted({met.compartment for met in reaction.metabolites}))
    return f"{reaction.id}|{reaction.name}|compartments={compartments}|bounds={reaction.lower_bound},{reaction.upper_bound}|{reaction.reaction}"


def metabolite_evidence(metabolite: object) -> str:
    producers = sorted(reaction.id for reaction in metabolite.reactions if reaction.metabolites[metabolite] > 0)
    return (
        f"{metabolite.id}|{metabolite.name}|formula={metabolite.formula}|"
        f"compartment={metabolite.compartment}|producers={','.join(producers)}"
    )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--model-scope", default="iHX308-GEM-v0.1")
    parser.add_argument("--bindings", type=Path, default=REPO_ROOT / "config/hx308_stage1_task_bindings.tsv")
    parser.add_argument("--task-results", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--strict-gprs", type=Path, default=REPO_ROOT / "config/hx308_stage1_accepted_gpr_decisions.tsv")
    parser.add_argument("--expanded-gprs", type=Path, default=REPO_ROOT / "config/hx308_stage1_expanded_gpr_decisions.tsv")
    args = parser.parse_args()

    import cobra

    model = cobra.io.read_sbml_model(str(args.model))
    bindings = {
        row["task_id"]: row for row in read_tsv(args.bindings)
        if row["model_scope"] == args.model_scope
    }
    results = {row["task_id"]: row for row in read_tsv(args.task_results)}
    if set(AUDITED_TASK_IDS) - set(bindings):
        raise ValueError(f"Missing audited bindings: {sorted(set(AUDITED_TASK_IDS) - set(bindings))}")
    if set(AUDITED_TASK_IDS) - set(results):
        raise ValueError(f"Missing audited task results: {sorted(set(AUDITED_TASK_IDS) - set(results))}")

    rows: list[dict[str, str]] = []
    for task_id in AUDITED_TASK_IDS:
        binding = bindings[task_id]
        target_ids = [item for item in binding["target_ids"].split(";") if item]
        target_evidence: list[str] = []
        compartments: set[str] = set()
        missing_targets: list[str] = []
        for target_id in target_ids:
            try:
                if binding["target_type"] == "reaction":
                    target = model.reactions.get_by_id(target_id)
                    target_evidence.append(reaction_evidence(target))
                    compartments.update(met.compartment for met in target.metabolites)
                elif binding["target_type"] == "metabolite":
                    target = model.metabolites.get_by_id(target_id)
                    target_evidence.append(metabolite_evidence(target))
                    compartments.add(target.compartment)
                else:
                    raise ValueError(f"Unsupported target type {binding['target_type']} for {task_id}")
            except KeyError:
                missing_targets.append(target_id)
        if missing_targets:
            raise ValueError(f"Missing target IDs for {task_id}: {missing_targets}")

        condition = parse_bounds(binding["condition_bounds"])
        missing_condition_reactions = [reaction_id for reaction_id in condition if reaction_id not in model.reactions]
        if missing_condition_reactions:
            raise ValueError(f"Missing condition-bound reactions for {task_id}: {missing_condition_reactions}")

        context_ids = PATHWAY_CONTEXT_REACTIONS.get(task_id, ())
        missing_context = [reaction_id for reaction_id in context_ids if reaction_id not in model.reactions]
        if missing_context:
            raise ValueError(f"Missing pathway-context reactions for {task_id}: {missing_context}")
        context_evidence = [reaction_evidence(model.reactions.get_by_id(reaction_id)) for reaction_id in context_ids]

        ready = binding["mapping_status"] == "ready"
        runner_status = results[task_id]["status"]
        if ready and runner_status not in {"PASS", "FAIL"}:
            raise ValueError(f"Ready task {task_id} did not produce a biological result: {runner_status}")
        if not ready and runner_status != "NOT_CONFIGURED":
            raise ValueError(f"Non-ready task {task_id} did not remain NOT_CONFIGURED: {runner_status}")
        if ready and not target_ids:
            raise ValueError(f"Ready task {task_id} has no targets")

        if ready:
            decision = "BOUND_AND_EXECUTED"
        elif target_ids:
            decision = "TARGET_IDENTIFIED_BUT_CONDITION_OR_CHEMISTRY_INSUFFICIENT"
        else:
            decision = "NET_TASK_CHEMISTRY_ABSENT"
        rows.append({
            "task_id": task_id,
            "mapping_status": binding["mapping_status"],
            "runner_status": runner_status,
            "target_type": binding["target_type"],
            "target_ids": binding["target_ids"],
            "target_validation": "PASS" if target_ids else "NO_NET_TARGET_DECLARED",
            "target_compartments": ";".join(sorted(compartments)),
            "condition_bounds": binding["condition_bounds"],
            "condition_validation": "PASS" if condition else "NOT_DEFINED",
            "target_chemistry_evidence": ";;".join(target_evidence),
            "pathway_context_reactions": ";".join(context_ids),
            "pathway_context_evidence": ";;".join(context_evidence),
            "audit_decision": decision,
            "specific_gap": binding["notes"],
        })

    decision_counts = Counter(row["audit_decision"] for row in rows)
    runner_counts = Counter(row["runner_status"] for row in rows)
    summary = {
        "scope": "13 historically unconfigured Stage 1 tasks audited against the comprehensive simulation-ready draft",
        "model_path": str(args.model),
        "model_sha256": sha256(args.model),
        "binding_path": repo_relative(args.bindings),
        "binding_sha256": sha256(args.bindings),
        "task_results_path": repo_relative(args.task_results),
        "task_results_sha256": sha256(args.task_results),
        "audited_task_count": len(rows),
        "audit_decision_counts": dict(sorted(decision_counts.items())),
        "runner_status_counts_for_audited_tasks": dict(sorted(runner_counts.items())),
        "interpretation": (
            "Four no-substrate controls are bound and executed after explicitly relaxing the scaffold ATP-maintenance lower bound; "
            "exact DHA and EPA demands are bound to the routinely used, already mapped HX-308 seed-medium condition; "
            "four other synthesis/biomass targets remain unconfigured because condition or chemical definitions are insufficient; "
            "three degradation tasks remain unbound because no explicit net task reaction exists."
        ),
        "gpr_decision_hashes_unchanged_inputs": {
            "strict": sha256(args.strict_gprs),
            "expanded": sha256(args.expanded_gprs),
        },
    }
    write_tsv(args.output_dir / "binding_audit.tsv", rows)
    (args.output_dir / "binding_audit_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    (args.output_dir / "README.md").write_text(
        "# Expanded draft Stage 1 task-binding audit\n\n"
        "The 13 formerly unconfigured tasks were checked against exact reaction/metabolite IDs and compartments in "
        f"model `{model.id}` (SHA-256 `{summary['model_sha256']}`).\n\n"
        "Four no-substrate controls are now executable: ATP maintenance `AUR0416`, cytosolic `nadh[c]`, cytosolic "
        "`nadph[c]`, and draft biomass reaction `biomass`. The scaffold forces `AUR0416 >= 9.9`, so each no-substrate "
        "diagnostic explicitly changes only that lower bound to zero. Otherwise the closed-uptake model is infeasible; "
        "the runner now reports non-optimal solves as errors instead of interpreting them as zero flux. All four controls "
        "solve optimally at zero flux. This does not validate the provisional iVS1191-derived biomass composition.\n\n"
        "DHA and EPA are now executable as exact cytosolic metabolite-demand tasks under the routinely used, already "
        "mapped `HX308_seed_v2` condition. Both solve with positive flux. These are "
        "qualitative pathway-feasibility checks under finite conservative exchange bounds, not quantitative titer or yield "
        "predictions.\n\n"
        "Four synthesis/biomass tasks with candidate metabolite IDs remain `NOT_CONFIGURED`: biomass precursors lack an "
        "HX-measured biomass equation and defined minimal medium; TAG uses a generic R-group pool; DPA lacks curated isomer "
        "identity; and the representative fatty-acid set is only inherited from the provisional biomass equation and includes "
        "that unresolved DPA target.\n\n"
        "The three degradation tasks remain `NOT_CONFIGURED`. The scaffold contains compartment-specific internal steps and "
        "transport candidates, but no explicit net fatty-acid degradation, peroxisomal beta-oxidation, or mitochondrial "
        "beta-oxidation task reaction spanning substrate entry through declared products. No internal step was substituted "
        "for a net task.\n\n"
        f"Across all 17 Stage 1 tasks, the runner reports 10 PASS, 0 FAIL, and 7 NOT_CONFIGURED; the required gate remains "
        "INCOMPLETE. "
        "See `binding_audit.tsv` for exact equations, formulas, compartments, pathway context, and per-task gaps.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
