"""Build a traceable iHX308 v0.1 gap baseline for the v0.2 workflow.

The builder treats the published v0.1 bundle and its scored MEMOTE report as
immutable evidence.  In particular, it reuses the exact MEMOTE reaction lists
instead of silently recomputing FVA with different software or parameters.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.metadata
import json
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


BASELINE_TAG = "ihx308-v0.1-stage1.1-baseline"
BASELINE_COMMIT = "b47fa90"
PROTEIN_RELATIVE_PATH = "data/raw/hx308/intake/02_genome_annotation/HX.308.pep"
PROTEIN_SHA256 = "e784a0c31d93e619097caaccc66a4a50d33b780f02b10aea57822ee360575bec"
PROTEIN_COUNT = 9326

BASELINE_FIELDS = (
    "reaction_id", "name", "subsystem", "equation", "lower_bound",
    "upper_bound", "direction", "compartments", "boundary",
    "modeling_construct", "gpr", "candidate_gpr", "gene_ids", "gene_count",
    "complex_status", "in_v01_full", "in_v01_simulation_ready",
    "in_v01_high_confidence", "simulation_status", "chemistry_status",
    "mass_balance_status", "charge_balance_status",
    "memote_mass_balance_failure", "blocked_status",
    "stoichiometric_cycle_status", "energy_cycle_status", "source_model",
    "source_reaction_id", "reaction_cluster_id", "existing_decision_id",
    "existing_chemistry_decision", "existing_reactivation_decision",
    "existing_reason_codes", "task_ids", "task_link_methods",
    "not_configured_task_ids", "target_modules", "priority", "priority_reason",
    "source_run_status", "observation_status", "baseline_evidence_source",
)

BACKLOG_FIELDS = (
    "reaction_id", "priority", "priority_reason", "target_modules",
    "simulation_status", "mass_balance_status", "charge_balance_status",
    "blocked_status", "stoichiometric_cycle_status", "energy_cycle_status",
    "task_ids", "task_link_methods", "not_configured_task_ids",
    "existing_chemistry_decision", "source_model", "source_reaction_id",
    "reaction_cluster_id",
)

STANDARD_ELEMENTS = {
    "Ac", "Ag", "Al", "Am", "Ar", "As", "At", "Au", "B", "Ba", "Be",
    "Bh", "Bi", "Bk", "Br", "C", "Ca", "Cd", "Ce", "Cf", "Cl", "Cm",
    "Cn", "Co", "Cr", "Cs", "Cu", "Db", "Ds", "Dy", "Er", "Es", "Eu",
    "F", "Fe", "Fl", "Fm", "Fr", "Ga", "Gd", "Ge", "H", "He", "Hf",
    "Hg", "Ho", "Hs", "I", "In", "Ir", "K", "Kr", "La", "Li", "Lr",
    "Lu", "Lv", "Mc", "Md", "Mg", "Mn", "Mo", "Mt", "N", "Na", "Nb",
    "Nd", "Ne", "Nh", "Ni", "No", "Np", "O", "Og", "Os", "P", "Pa",
    "Pb", "Pd", "Pm", "Po", "Pr", "Pt", "Pu", "Ra", "Rb", "Re", "Rf",
    "Rg", "Rh", "Rn", "Ru", "S", "Sb", "Sc", "Se", "Sg", "Si", "Sm",
    "Sn", "Sr", "Ta", "Tb", "Tc", "Te", "Th", "Ti", "Tl", "Tm", "Ts",
    "U", "V", "W", "Xe", "Y", "Yb", "Zn", "Zr",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def write_tsv(
    path: Path,
    fieldnames: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _git(root: Path, *args: str) -> str:
    return subprocess.run(
        ["git", *args], cwd=root, check=True, text=True, capture_output=True
    ).stdout.strip()


def _annotation_text(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, (list, tuple, set)):
        return ";".join(sorted(str(item) for item in value))
    return str(value)


def _boolean(value: bool) -> str:
    return str(bool(value)).lower()


def _format_number(value: float) -> str:
    return format(float(value), ".15g")


def _is_lfs_pointer(path: Path) -> bool:
    try:
        return path.read_bytes()[:200].startswith(
            b"version https://git-lfs.github.com/spec/v1\n"
        )
    except OSError:
        return False


def _lfs_pointer_metadata(path: Path) -> tuple[str, int]:
    text = path.read_text(encoding="utf-8")
    oid = re.search(r"^oid sha256:([0-9a-f]{64})$", text, re.MULTILINE)
    size = re.search(r"^size ([0-9]+)$", text, re.MULTILINE)
    if not oid or not size:
        raise ValueError(f"Malformed Git LFS pointer: {path}")
    return oid.group(1), int(size.group(1))


def validate_v01_artifacts(bundle_dir: Path, manifest: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Validate materialized artifacts or the identity encoded by LFS pointers."""
    rows: list[dict[str, Any]] = []
    for role, artifact in sorted(manifest["artifacts"].items()):
        path = bundle_dir / artifact["path"]
        if not path.is_file():
            raise FileNotFoundError(f"Missing v0.1 artifact: {path}")
        expected_sha = str(artifact["sha256"])
        expected_bytes = int(artifact["bytes"])
        if _is_lfs_pointer(path):
            observed_sha, observed_bytes = _lfs_pointer_metadata(path)
            storage_state = "git_lfs_pointer_not_materialized"
            validation = "PASS_pointer_identity"
        else:
            observed_sha = sha256(path)
            observed_bytes = path.stat().st_size
            storage_state = "materialized"
            validation = "PASS_content_identity"
        if observed_sha != expected_sha or observed_bytes != expected_bytes:
            raise ValueError(
                f"v0.1 artifact identity mismatch for {role}: "
                f"expected {expected_sha}/{expected_bytes}, observed "
                f"{observed_sha}/{observed_bytes}"
            )
        rows.append({
            "role": role,
            "path": str(path.relative_to(bundle_dir.parent.parent.parent.parent)),
            "expected_sha256": expected_sha,
            "expected_bytes": expected_bytes,
            "storage_state": storage_state,
            "validation": validation,
        })
    return rows


def load_memote_evidence(path: Path) -> dict[str, Any]:
    """Load the exact per-reaction QA evidence frozen by MEMOTE v0.17.0."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        report = json.load(handle)
    tests = report["tests"]
    energy_data = tests["test_detect_energy_generating_cycles"]["data"]
    energy_reactions = sorted({
        reaction_id
        for reaction_ids in energy_data.values()
        for reaction_id in reaction_ids
    })
    return {
        "mass_balance_failures": sorted(tests["test_reaction_mass_balance"]["data"]),
        "blocked_reactions": sorted(tests["test_blocked_reactions"]["data"]),
        "stoichiometric_cycle_reactions": sorted(
            tests["test_find_stoichiometrically_balanced_cycles"]["data"]
        ),
        "energy_cycle_reactions": energy_reactions,
        "energy_cycle_failed_couples": sorted(
            key
            for key, status in tests["test_detect_energy_generating_cycles"]["result"].items()
            if status == "failed"
        ),
        "source_sha256": sha256(path),
    }


def _is_modeling_construct(reaction: Any) -> bool:
    annotation = reaction.annotation or {}
    sbo = _annotation_text(annotation.get("sbo"))
    identifier = reaction.id.lower()
    name = (reaction.name or "").lower()
    return bool(
        reaction.boundary
        or "SBO:0000629" in sbo
        or "biomass" in identifier
        or "biomass" in name
    )


def _formula_has_generic_symbol(formula: str) -> bool:
    if not formula:
        return False
    symbols = re.findall(r"[A-Z][a-z]?", formula)
    return bool(
        re.search(r"[()*]|(^|[^A-Za-z])n([^A-Za-z]|$)", formula)
        or any(symbol not in STANDARD_ELEMENTS for symbol in symbols)
    )


def classify_balance(reaction: Any) -> tuple[str, str]:
    """Return explicit mass and charge states without treating NA as pass."""
    if _is_modeling_construct(reaction):
        return "not_applicable_modeling_construct", "not_applicable_modeling_construct"
    metabolites = list(reaction.metabolites)
    if any(not (metabolite.formula or "").strip() for metabolite in metabolites):
        mass_status = "incomplete_missing_formula"
    elif any(_formula_has_generic_symbol(metabolite.formula or "") for metabolite in metabolites):
        mass_status = "incomplete_generic_formula"
    else:
        imbalance = reaction.check_mass_balance()
        mass_imbalance = {key: value for key, value in imbalance.items() if key != "charge"}
        mass_status = "unbalanced" if mass_imbalance else "balanced"

    if any(metabolite.charge is None for metabolite in metabolites):
        charge_status = "incomplete_missing_charge"
    else:
        imbalance = reaction.check_mass_balance()
        charge_status = "unbalanced" if abs(float(imbalance.get("charge", 0))) > 1e-9 else "balanced"
    return mass_status, charge_status


def _direction(lower_bound: float, upper_bound: float) -> str:
    if lower_bound == 0 and upper_bound == 0:
        return "closed"
    if lower_bound < 0 < upper_bound:
        return "reversible"
    if upper_bound <= 0 and lower_bound < 0:
        return "reverse_only"
    if lower_bound >= 0 and upper_bound > 0:
        return "forward_only"
    return "invalid_or_unsupported_bounds"


def load_priority_rules(path: Path) -> list[dict[str, Any]]:
    rules: list[dict[str, Any]] = []
    seen: set[str] = set()
    for row in read_tsv(path):
        if row["rule_id"] in seen:
            raise ValueError(f"Duplicate priority rule: {row['rule_id']}")
        seen.add(row["rule_id"])
        rules.append({
            **row,
            "pattern_fields": tuple(row["pattern_fields"].split(";")),
            "compiled_pattern": re.compile(row["pattern"]),
            "order": int(row["order"]),
        })
    return sorted(rules, key=lambda row: row["order"])


def _task_links(
    model: Any,
    task_rows: Sequence[Mapping[str, str]],
) -> dict[str, dict[str, str]]:
    """Map tasks to reactions while preserving the strength of each linkage."""
    links: dict[str, dict[str, str]] = defaultdict(dict)
    reaction_ids = {reaction.id for reaction in model.reactions}
    metabolite_index = {metabolite.id: metabolite for metabolite in model.metabolites}
    token_pattern = re.compile(r"[A-Za-z][A-Za-z0-9_().\[\]-]*")
    for task in task_rows:
        targets = [item for item in task.get("target_ids", "").split(";") if item]
        detail_tokens = set(token_pattern.findall(task.get("details", "")))
        for identifier in targets:
            if identifier in reaction_ids:
                links[identifier][task["task_id"]] = "explicit_reaction_target"
            elif identifier in metabolite_index:
                for reaction in metabolite_index[identifier].reactions:
                    links[reaction.id].setdefault(
                        task["task_id"], "target_metabolite_adjacent"
                    )
        for identifier in sorted(detail_tokens & reaction_ids):
            links[identifier].setdefault(
                task["task_id"], "explicit_reaction_mentioned_in_task_details"
            )
    return links


def _priority(
    values: Mapping[str, str],
    rules: Sequence[Mapping[str, Any]],
    qa: Mapping[str, set[str]],
    decision: Mapping[str, str],
) -> tuple[str, list[str], list[str]]:
    reaction_id = values["reaction_id"]
    reasons: list[str] = []
    modules: list[str] = []
    if reaction_id in qa["mass"]:
        reasons.append("v0.1 MEMOTE mass-balance failure in simulation-ready model")
    if reaction_id in qa["energy"]:
        reasons.append("v0.1 MEMOTE erroneous energy-cycle participant")
    if reaction_id in qa["cycle"]:
        reasons.append("v0.1 MEMOTE stoichiometrically balanced-cycle participant")
    priority = "P0" if reasons else ""

    for rule in rules:
        haystack = "\n".join(values.get(field, "") for field in rule["pattern_fields"])
        if rule["compiled_pattern"].search(haystack):
            modules.append(rule["module"])
            if not priority:
                priority = rule["priority"]
            reasons.append(rule["reason"])

    if not priority and decision:
        if decision.get("proposed_gpr") or decision.get("candidate_database_ids"):
            priority = "P2"
            reasons.append("Existing v0.1 GPR or database candidate requires adjudication")
        else:
            priority = "P3"
            reasons.append("Unresolved v0.1 chemistry/GPR candidate without P0/P1 target match")
    if not priority:
        priority = "P4"
        reasons.append("Accepted v0.1 reaction outside current P0/P1 target modules")
    return priority, sorted(set(modules)), list(dict.fromkeys(reasons))


def build_reaction_baseline(
    full_model: Any,
    simulation_model: Any,
    decisions: Sequence[Mapping[str, str]],
    tasks: Sequence[Mapping[str, str]],
    memote: Mapping[str, Any],
    priority_rules: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    """Build one and only one baseline record for every v0.1 Full reaction."""
    full_ids = {reaction.id for reaction in full_model.reactions}
    simulation_ids = {reaction.id for reaction in simulation_model.reactions}
    if not simulation_ids <= full_ids:
        raise ValueError("v0.1 simulation-ready reactions are not a subset of Full")
    decision_by_reaction: dict[str, Mapping[str, str]] = {}
    for decision in decisions:
        reaction_id = decision["reaction_id"]
        if reaction_id in decision_by_reaction:
            raise ValueError(f"Duplicate v0.1 chemistry decision: {reaction_id}")
        decision_by_reaction[reaction_id] = decision
    if set(decision_by_reaction) != full_ids - simulation_ids:
        raise ValueError(
            "v0.1 decision IDs do not exactly equal Full minus simulation-ready"
        )

    task_by_id = {row["task_id"]: row for row in tasks}
    task_links = _task_links(full_model, tasks)
    mass_failures = set(memote["mass_balance_failures"])
    blocked = set(memote["blocked_reactions"])
    cycles = set(memote["stoichiometric_cycle_reactions"])
    energy = set(memote["energy_cycle_reactions"])
    qa_sets = {"mass": mass_failures, "cycle": cycles, "energy": energy}
    if not (mass_failures | blocked | cycles | energy) <= simulation_ids:
        raise ValueError("MEMOTE reaction evidence contains IDs outside simulation-ready")

    rows: list[dict[str, Any]] = []
    for reaction in sorted(full_model.reactions, key=lambda item: item.id):
        identifier = reaction.id
        annotation = reaction.annotation or {}
        decision = decision_by_reaction.get(identifier, {})
        in_simulation = identifier in simulation_ids
        nonzero_bounds = reaction.lower_bound != 0 or reaction.upper_bound != 0
        mass_status, charge_status = classify_balance(reaction)
        priority_values = {
            "reaction_id": identifier,
            "name": reaction.name or "",
            "subsystem": reaction.subsystem or "",
            "equation": reaction.build_reaction_string(),
        }
        compartments = sorted({m.compartment or "" for m in reaction.metabolites})
        task_link_methods = dict(task_links.get(identifier, {}))
        task_risk_ids = sorted(
            task_id
            for task_id, method in task_link_methods.items()
            if method == "explicit_reaction_target"
            and task_by_id[task_id]["status"] == "PASS"
            and task_by_id[task_id].get("required_for_release", "").lower() == "true"
        )
        priority, modules, reasons = _priority(
            priority_values, priority_rules, qa_sets, decision
        )
        if task_risk_ids:
            priority = "P0"
            reasons = [
                reason for reason in reasons
                if reason != "Accepted v0.1 reaction outside current P0/P1 target modules"
            ]
            reasons.insert(
                0,
                "Direct reaction target of configured required v0.1 task(s): "
                + ",".join(task_risk_ids),
            )
        task_context = "\n".join((
            priority_values["name"], priority_values["subsystem"],
            priority_values["equation"], ";".join(compartments),
        )).lower()
        if "beta_oxidation" in modules:
            task_link_methods.setdefault(
                "FATTY_ACID_DEGRADATION", "module_rule_beta_oxidation"
            )
            if "x" in compartments or "peroxisom" in task_context:
                task_link_methods.setdefault(
                    "BETA_OXIDATION_PEROXISOME", "module_and_compartment_rule"
                )
            if (
                "m" in compartments
                or "mitochond" in task_context
                or "carnitin" in task_context
            ):
                task_link_methods.setdefault(
                    "BETA_OXIDATION_MITOCHONDRION", "module_and_compartment_rule"
                )
        linked_tasks = sorted(task_link_methods)
        not_configured_tasks = [
            task_id for task_id in linked_tasks
            if task_by_id[task_id]["status"] == "NOT_CONFIGURED"
        ]
        issue_observed = bool(
            identifier in mass_failures
            or identifier in blocked
            or identifier in cycles
            or identifier in energy
            or decision
        )
        row = {
            **priority_values,
            "lower_bound": _format_number(reaction.lower_bound),
            "upper_bound": _format_number(reaction.upper_bound),
            "direction": _direction(reaction.lower_bound, reaction.upper_bound),
            "compartments": ";".join(compartments),
            "boundary": _boolean(reaction.boundary),
            "modeling_construct": _boolean(_is_modeling_construct(reaction)),
            "gpr": reaction.gene_reaction_rule,
            "candidate_gpr": decision.get("proposed_gpr", ""),
            "gene_ids": ";".join(sorted(gene.id for gene in reaction.genes)),
            "gene_count": len(reaction.genes),
            "complex_status": decision.get(
                "incomplete_complex_gate",
                _annotation_text(annotation.get("hx308.gpr_completeness")) or "not_recorded",
            ),
            "in_v01_full": "true",
            "in_v01_simulation_ready": _boolean(in_simulation),
            "in_v01_high_confidence": "not_applicable",
            "simulation_status": "active" if in_simulation and nonzero_bounds else "inactive_retained",
            "chemistry_status": _annotation_text(annotation.get("hx308.chemistry_status")) or "not_recorded",
            "mass_balance_status": mass_status,
            "charge_balance_status": charge_status,
            "memote_mass_balance_failure": _boolean(identifier in mass_failures),
            "blocked_status": (
                "blocked" if identifier in blocked else "not_blocked"
            ) if in_simulation else "not_assessed_v01_simulation_ready",
            "stoichiometric_cycle_status": (
                "cycle_participant" if identifier in cycles else "not_detected"
            ) if in_simulation else "not_assessed_v01_simulation_ready",
            "energy_cycle_status": (
                "cycle_participant" if identifier in energy else "not_detected"
            ) if in_simulation else "not_assessed_v01_simulation_ready",
            "source_model": decision.get("source_model", "") or _annotation_text(
                annotation.get("hx308.union_source_model") or annotation.get("hx308.source_model")
            ) or "iHX308_v0.1_bundle_unattributed",
            "source_reaction_id": decision.get("source_reaction_id", "") or _annotation_text(
                annotation.get("hx308.union_source_reaction_id")
                or annotation.get("hx308.source_reaction_id")
            ) or identifier,
            "reaction_cluster_id": decision.get("reaction_cluster_id", "") or _annotation_text(
                annotation.get("hx308.union_cluster_id")
            ),
            "existing_decision_id": decision.get("decision_id", ""),
            "existing_chemistry_decision": decision.get("chemistry_decision", "accepted_in_v01_simulation_ready"),
            "existing_reactivation_decision": decision.get("reactivation_decision", "not_applicable"),
            "existing_reason_codes": decision.get("reason_codes", ""),
            "task_ids": ";".join(linked_tasks),
            "task_link_methods": ";".join(
                f"{task_id}:{task_link_methods[task_id]}" for task_id in linked_tasks
            ),
            "not_configured_task_ids": ";".join(not_configured_tasks),
            "target_modules": ";".join(modules),
            "priority": priority,
            "priority_reason": "; ".join(reasons),
            "source_run_status": "completed",
            "observation_status": "hit" if issue_observed else "no_hit",
            "baseline_evidence_source": "v01_bundle+memote_0.17.0_scored_report",
        }
        rows.append(row)
    if len(rows) != len(full_ids) or len({row["reaction_id"] for row in rows}) != len(rows):
        raise ValueError("Reaction baseline is not one-to-one with v0.1 Full")
    return rows


def _validate_scoring_policy(path: Path) -> dict[str, float]:
    rows = read_tsv(path)
    sums: dict[str, float] = defaultdict(float)
    for row in rows:
        sums[row["score_domain"]] += float(row["weight"])
    for domain, total in sums.items():
        if abs(total - 1.0) > 1e-9:
            raise ValueError(f"Scoring weights for {domain} sum to {total}, not 1")
    return {domain: round(total, 12) for domain, total in sums.items()}


def _validate_status_crosswalk(path: Path) -> int:
    rows = read_tsv(path)
    keys = [(row["domain"], row["raw_status"]) for row in rows]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate status-crosswalk key")
    allowed_runs = {
        "completed", "not_run_unlicensed", "not_run_invalid_input",
        "not_run_out_of_scope", "failed_runtime",
    }
    allowed_observations = {
        "support", "no_support", "hit", "no_hit", "call", "no_call",
        "conflict", "not_applicable",
    }
    for row in rows:
        if row["source_run_status"] not in allowed_runs:
            raise ValueError(f"Unknown source_run_status: {row['source_run_status']}")
        if row["observation_status"] not in allowed_observations:
            raise ValueError(f"Unknown observation_status: {row['observation_status']}")
    return len(rows)


def _package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "not_installed"


def _count_fasta(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(line.startswith(b">") for line in handle)


def _artifact_record(path: Path, root: Path, rows: int | None = None) -> dict[str, Any]:
    record: dict[str, Any] = {
        "path": str(path.relative_to(root)),
        "sha256": sha256(path),
        "bytes": path.stat().st_size,
    }
    if rows is not None:
        record["rows"] = rows
    return record


def _schema() -> dict[str, Any]:
    return {
        "schema_version": "1.0.0",
        "missing_value_rule": "Empty string means not recorded; canonical NA states are explicit enumerations.",
        "tables": {
            "v01_reaction_baseline.tsv": {
                "primary_key": ["reaction_id"],
                "required_columns": list(BASELINE_FIELDS),
                "row_expectation": 4046,
                "enums": {
                    "in_v01_high_confidence": ["not_applicable"],
                    "priority": ["P0", "P1", "P2", "P3", "P4"],
                    "source_run_status": ["completed"],
                    "observation_status": ["hit", "no_hit"],
                },
            },
            "v01_unresolved_registry.tsv": {
                "primary_key": ["decision_id"],
                "row_expectation": 1052,
                "filter": "chemistry_decision == unresolved_retained_disabled",
            },
            "v02_priority_backlog.tsv": {
                "primary_key": ["reaction_id"],
                "required_columns": list(BACKLOG_FIELDS),
                "row_expectation": 4046,
                "enums": {"priority": ["P0", "P1", "P2", "P3", "P4"]},
            },
        },
    }


def build_bundle(root: Path, output: Path) -> dict[str, Any]:
    """Build and validate the Step 0/1 baseline bundle."""
    from cobra.io import load_json_model

    bundle = root / "models/hx308/stage1/v0.1"
    manifest_path = bundle / "manifest.json"
    full_path = bundle / "models/iHX308-GENRE-v0.1-full.json"
    simulation_path = bundle / "models/iHX308-GEM-v0.1-simulation-ready.json"
    decisions_path = bundle / "tables/reaction_chemistry_decisions.tsv"
    tasks_path = bundle / "tables/metabolic_tasks.tsv"
    memote_path = root / "reports/hx308-stage1-chemistry-repair/memote/memote.scored.json.gz"
    protein_path = root / PROTEIN_RELATIVE_PATH
    priority_rules_path = root / "config/hx308_v02_priority_rules.tsv"
    scoring_policy_path = root / "config/hx308_v02_evidence_scoring_policy.tsv"
    status_crosswalk_path = root / "config/hx308_v02_status_crosswalk.tsv"

    resolved_tag = _git(root, "rev-list", "-n", "1", BASELINE_TAG)
    if not resolved_tag.startswith(BASELINE_COMMIT):
        raise ValueError(f"Baseline tag resolves to {resolved_tag}, expected {BASELINE_COMMIT}")
    if subprocess.run(
        ["git", "merge-base", "--is-ancestor", BASELINE_COMMIT, "HEAD"], cwd=root
    ).returncode != 0:
        raise ValueError("Current branch is not descended from the v0.1 engineering baseline")
    current_commit = _git(root, "rev-parse", "HEAD")

    manifest = read_json(manifest_path)
    artifact_validation = validate_v01_artifacts(bundle, manifest)
    protein_observed_sha = sha256(protein_path)
    protein_observed_count = _count_fasta(protein_path)
    if protein_observed_sha != PROTEIN_SHA256 or protein_observed_count != PROTEIN_COUNT:
        raise ValueError("Frozen HX308 protein input does not match protocol identity")

    full_model = load_json_model(str(full_path))
    simulation_model = load_json_model(str(simulation_path))
    decisions = read_tsv(decisions_path)
    tasks = read_tsv(tasks_path)
    memote = load_memote_evidence(memote_path)
    priority_rules = load_priority_rules(priority_rules_path)
    scoring_weight_sums = _validate_scoring_policy(scoring_policy_path)
    status_crosswalk_rows = _validate_status_crosswalk(status_crosswalk_path)
    git_lfs_available = shutil.which("git-lfs") is not None
    baseline = build_reaction_baseline(
        full_model, simulation_model, decisions, tasks, memote, priority_rules
    )

    task_counts = Counter(row["status"] for row in tasks)
    decision_counts = Counter(row["chemistry_decision"] for row in decisions)
    priority_counts = Counter(row["priority"] for row in baseline)
    mass_balance_counts = Counter(row["mass_balance_status"] for row in baseline)
    charge_balance_counts = Counter(row["charge_balance_status"] for row in baseline)
    provenance_unattributed = sum(
        row["source_model"] == "iHX308_v0.1_bundle_unattributed" for row in baseline
    )
    if len(full_model.reactions) != 4046 or len(simulation_model.reactions) != 2988:
        raise ValueError("v0.1 model reaction counts differ from the frozen manifest")
    if len(decisions) != 1058 or decision_counts["unresolved_retained_disabled"] != 1052:
        raise ValueError("v0.1 decision ledger counts differ from the frozen manifest")
    expected_tasks = {"PASS": 10, "FAIL": 0, "NOT_CONFIGURED": 7, "ERROR": 0}
    if {key: task_counts.get(key, 0) for key in expected_tasks} != expected_tasks:
        raise ValueError("v0.1 task status counts differ from the frozen manifest")
    if any(
        not row["priority_reason"] or not row["source_model"]
        for row in baseline if row["priority"] in {"P0", "P1"}
    ):
        raise ValueError("P0/P1 backlog has an empty reason or source model")

    output.mkdir(parents=True, exist_ok=True)
    baseline_path = output / "v01_reaction_baseline.tsv"
    unresolved_path = output / "v01_unresolved_registry.tsv"
    backlog_path = output / "v02_priority_backlog.tsv"
    schema_path = output / "baseline_schema.json"
    qa_path = output / "v01_qa_baseline.json"
    freeze_path = output / "v02_input_freeze.json"
    v01_manifest_path = output / "v01_baseline_manifest.json"

    write_tsv(baseline_path, BASELINE_FIELDS, baseline)
    unresolved_rows = [
        {
            **decision,
            "v02_priority": next(
                row["priority"] for row in baseline if row["reaction_id"] == decision["reaction_id"]
            ),
            "v02_priority_reason": next(
                row["priority_reason"] for row in baseline if row["reaction_id"] == decision["reaction_id"]
            ),
        }
        for decision in decisions
        if decision["chemistry_decision"] == "unresolved_retained_disabled"
    ]
    unresolved_fields = tuple(decisions[0]) + ("v02_priority", "v02_priority_reason")
    write_tsv(unresolved_path, unresolved_fields, unresolved_rows)
    write_tsv(
        backlog_path,
        BACKLOG_FIELDS,
        ({field: row[field] for field in BACKLOG_FIELDS} for row in baseline),
    )
    write_json(schema_path, _schema())

    qa_baseline = {
        "baseline_model": "iHX308-GEM-v0.1-simulation-ready",
        "baseline_role": "engineering_accepted_chemistry_repair_draft",
        "memote": {
            "version": manifest["qa"]["memote_version"],
            "total_score": manifest["qa"]["memote_total_score"],
            "scored_report_path": str(memote_path.relative_to(root)),
            "scored_report_sha256": memote["source_sha256"],
            "mass_balance_failure_reactions": len(memote["mass_balance_failures"]),
            "blocked_reactions": len(memote["blocked_reactions"]),
            "stoichiometric_cycle_reactions": len(memote["stoichiometric_cycle_reactions"]),
            "energy_cycle_reactions": len(memote["energy_cycle_reactions"]),
            "energy_cycle_failed_couples": memote["energy_cycle_failed_couples"],
        },
        "metabolic_tasks": {
            "status_counts": expected_tasks,
            "required_task_gate": manifest["qa"]["required_task_gate"],
            "not_configured_task_ids": sorted(
                row["task_id"] for row in tasks if row["status"] == "NOT_CONFIGURED"
            ),
        },
        "full_static_balance_classification": {
            "mass": dict(sorted(mass_balance_counts.items())),
            "charge": dict(sorted(charge_balance_counts.items())),
            "note": "Full includes inactive retained candidates; MEMOTE counts above describe simulation-ready only and use MEMOTE exclusions.",
        },
        "provenance": {
            "reactions_without_original_model_annotation": provenance_unattributed,
            "fallback_source_label": "iHX308_v0.1_bundle_unattributed",
        },
        "canonical_sbml_revalidation": (
            "blocked_git_lfs_client_missing"
            if not git_lfs_available
            else "blocked_git_lfs_objects_not_materialized"
            if any(row["storage_state"] == "git_lfs_pointer_not_materialized" for row in artifact_validation)
            else "available_not_rerun_in_baseline_step"
        ),
    }
    write_json(qa_path, qa_baseline)

    input_freeze = {
        "freeze_date": date.today().isoformat(),
        "v01_engineering_baseline": {
            "tag": BASELINE_TAG,
            "resolved_commit": resolved_tag,
            "manifest_historical_source_commit": manifest["source_commit"],
            "distinction": "tag records later engineering acceptance; manifest source_commit records original bundle build provenance",
            "current_branch_commit_at_build": current_commit,
        },
        "protein_input": {
            "path": PROTEIN_RELATIVE_PATH,
            "sha256": protein_observed_sha,
            "records": protein_observed_count,
            "role": "sole primary sequence input for v0.2 localization and function evidence",
        },
        "long_read_transcriptome": {
            "state": "not_frozen_not_received",
            "blocking": False,
            "trigger": "versioned gene-model rebuild and mapping-difference audit",
            "required_pending_flag": "gene_model_pending_long_read",
        },
        "lipidomics": {
            "state": "not_frozen_not_received",
            "blocking": False,
            "trigger": "versioned biomass/lipid-coefficient update",
            "restriction": "reference species composition must not be labeled measured_HX308_species",
        },
        "runtime": {
            "python": sys.version.split()[0],
            "cobra": _package_version("cobra"),
            "python_libsbml": _package_version("python-libsbml"),
            "memote": _package_version("memote"),
            "git_lfs_client": "available" if git_lfs_available else "not_installed",
        },
        "v01_artifact_validation": artifact_validation,
    }
    write_json(freeze_path, input_freeze)

    readme_path = output / "README.md"
    readme_path.write_text(
        "# iHX308 v0.2 Step 0/1 baseline\n\n"
        "This directory is a generated, source-backed baseline; it is not a v0.2 "
        "model release. Rebuild it with `python scripts/build_hx308_v02_baseline.py`.\n\n"
        "## Frozen result\n\n"
        f"- Full GENRE: {len(full_model.reactions):,} reactions.\n"
        f"- Simulation-ready GEM: {len(simulation_model.reactions):,} reactions.\n"
        "- v0.1 high-confidence GEM: `not_applicable` because no such artifact exists.\n"
        f"- Unaccepted decisions: {len(decisions):,}; unresolved retained: "
        f"{len(unresolved_rows):,}.\n"
        f"- Priority queue: P0 {priority_counts['P0']:,}, P1 {priority_counts['P1']:,}, "
        f"P2 {priority_counts['P2']:,}, P3 {priority_counts['P3']:,}, "
        f"P4 {priority_counts['P4']:,}.\n"
        "- Tasks: 10 PASS, 0 FAIL, 7 NOT_CONFIGURED, 0 ERROR.\n\n"
        f"The Full static classification contains {mass_balance_counts['unbalanced']:,} "
        f"ordinary mass-unbalanced and {charge_balance_counts['unbalanced']:,} "
        "charge-unbalanced reactions; most are inactive retained candidates and are "
        "therefore distinct from simulation-ready MEMOTE failures. The original source "
        f"model annotation is absent for {provenance_unattributed:,} reactions; these are "
        "labeled `iHX308_v0.1_bundle_unattributed` rather than assigned a guessed source.\n\n"
        "P0 is derived from the exact v0.1 MEMOTE 0.17.0 reaction lists (mass-balance "
        "failure, stoichiometrically balanced cycles and erroneous energy cycles) plus "
        "direct reaction targets of configured, required v0.1 tasks. Target-metabolite "
        "neighbors and reactions merely mentioned in task details remain separately "
        "labeled and are not automatically promoted. "
        "Blocked status is retained as a separate diagnostic rather than automatically "
        "promoted to P0. P1 is generated from the versioned target-module rules in "
        "`config/hx308_v02_priority_rules.tsv`.\n\n"
        "## Limits\n\n"
        "The two SBML files are materialized and match the v0.1 manifest, but final "
        "canonical SBML revalidation remains blocked until a Git LFS client is available. "
        "Long-read transcriptome and lipidomics inputs are not frozen; their arrival "
        "triggers versioned follow-up builds and must not overwrite this baseline.\n",
        encoding="utf-8",
    )

    artifacts = {
        "readme": _artifact_record(readme_path, root),
        "reaction_baseline": _artifact_record(baseline_path, root, len(baseline)),
        "unresolved_registry": _artifact_record(unresolved_path, root, len(unresolved_rows)),
        "priority_backlog": _artifact_record(backlog_path, root, len(baseline)),
        "schema": _artifact_record(schema_path, root),
        "qa_baseline": _artifact_record(qa_path, root),
        "input_freeze": _artifact_record(freeze_path, root),
    }
    baseline_manifest = {
        "bundle_version": "iHX308-v0.2-step0-step1-baseline-v1",
        "generated_date": date.today().isoformat(),
        "build_command": "python scripts/build_hx308_v02_baseline.py",
        "source_commit_at_build": current_commit,
        "source_state": "working_tree_based_on_source_commit; builder and generated artifacts are committed together after validation",
        "v01_baseline_tag": BASELINE_TAG,
        "v01_baseline_commit": BASELINE_COMMIT,
        "counts": {
            "full_reactions": len(full_model.reactions),
            "simulation_ready_reactions": len(simulation_model.reactions),
            "v01_high_confidence": "not_applicable_no_artifact",
            "unaccepted_reactions": len(decisions),
            "unresolved_retained_disabled": len(unresolved_rows),
            "priority": dict(sorted(priority_counts.items())),
            "tasks": expected_tasks,
            "full_static_mass_balance": dict(sorted(mass_balance_counts.items())),
            "full_static_charge_balance": dict(sorted(charge_balance_counts.items())),
            "v01_bundle_unattributed_source": provenance_unattributed,
        },
        "configuration": {
            "priority_rules": _artifact_record(priority_rules_path, root, len(priority_rules)),
            "scoring_policy": {
                **_artifact_record(scoring_policy_path, root, 10),
                "weight_sums": scoring_weight_sums,
            },
            "status_crosswalk": _artifact_record(
                status_crosswalk_path, root, status_crosswalk_rows
            ),
        },
        "artifacts": artifacts,
        "qa_status": "PASS_STEP0_STEP1_BASELINE",
        "limitations": [
            "No v0.1 high-confidence model exists; membership is explicitly not_applicable.",
            (
                "Canonical SBML revalidation remains blocked because the Git LFS client is not installed."
                if not git_lfs_available
                else "Canonical SBML revalidation was not rerun in this baseline-only step."
            ),
            "MEMOTE reaction lists are frozen v0.1 evidence, not recomputed v0.2 results.",
        ],
    }
    write_json(v01_manifest_path, baseline_manifest)
    return baseline_manifest
