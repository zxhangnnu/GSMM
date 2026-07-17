#!/usr/bin/env python3
"""Publish the HX-308 Stage 1.1 full-GENRE/simulation-ready v0.1 bundle."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path
from typing import Any, Iterable, Mapping


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "models/hx308/stage1/v0.1"

PAYLOADS = {
    "full_genre_sbml": (
        "data/processed/hx308/model/stage1_chemistry_repair/"
        "iHX308-GENRE-v0.1-chemistry-repaired.xml",
        "models/iHX308-GENRE-v0.1-full.xml",
    ),
    "full_genre_json": (
        "data/processed/hx308/model/stage1_chemistry_repair/"
        "iHX308-GENRE-v0.1-chemistry-repaired.json",
        "models/iHX308-GENRE-v0.1-full.json",
    ),
    "simulation_ready_sbml": (
        "data/processed/hx308/model/stage1_chemistry_repair/"
        "iHX308-GEM-v0.1-chemistry-repair-simulation-ready.xml",
        "models/iHX308-GEM-v0.1-simulation-ready.xml",
    ),
    "simulation_ready_json": (
        "data/processed/hx308/model/stage1_chemistry_repair/"
        "iHX308-GEM-v0.1-chemistry-repair-simulation-ready.json",
        "models/iHX308-GEM-v0.1-simulation-ready.json",
    ),
    "reaction_chemistry_decisions": (
        "data/processed/hx308/model/stage1_chemistry_repair/"
        "chemistry_repair_decisions.tsv",
        "tables/reaction_chemistry_decisions.tsv",
    ),
    "mnxref_repair_candidates": (
        "reports/hx308-stage1-chemistry-repair/mnxref_repair_candidates.tsv",
        "tables/mnxref_repair_candidates.tsv",
    ),
    "metabolic_tasks": (
        "reports/hx308-stage1-chemistry-repair/metabolic_tasks.tsv",
        "tables/metabolic_tasks.tsv",
    ),
    "memote_scorecard": (
        "reports/hx308-stage1-chemistry-repair/memote/memote_scorecard.tsv",
        "tables/memote_scorecard.tsv",
    ),
    "chemistry_resource_manifest": (
        "reports/hx308-chemistry-repair-resources/resource_manifest.tsv",
        "tables/chemistry_resource_manifest.tsv",
    ),
    "chemistry_repair_summary": (
        "data/processed/hx308/model/stage1_chemistry_repair/summary.json",
        "qa/chemistry_repair_summary.json",
    ),
    "full_genre_sbml_roundtrip": (
        "reports/hx308-stage1-chemistry-repair/full_genre_sbml_roundtrip.json",
        "qa/full_genre_sbml_roundtrip.json",
    ),
    "simulation_ready_sbml_roundtrip": (
        "reports/hx308-stage1-chemistry-repair/"
        "simulation_ready_sbml_roundtrip.json",
        "qa/simulation_ready_sbml_roundtrip.json",
    ),
    "mnxref_repair_summary": (
        "reports/hx308-stage1-chemistry-repair/mnxref_repair_summary.json",
        "qa/mnxref_repair_summary.json",
    ),
    "metabolic_tasks_summary": (
        "reports/hx308-stage1-chemistry-repair/metabolic_tasks_summary.json",
        "qa/metabolic_tasks_summary.json",
    ),
    "memote_run_metadata": (
        "reports/hx308-stage1-chemistry-repair/memote/run_metadata.json",
        "qa/memote_run_metadata.json",
    ),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_copy(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    shutil.copy2(source, temporary)
    temporary.replace(destination)


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(
    path: Path, fieldnames: Iterable[str], rows: Iterable[Mapping[str, Any]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=tuple(fieldnames), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _json(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def export_model_tables(model_path: Path, role: str, output: Path) -> list[Path]:
    """Export complete reaction, metabolite, gene and summary parameters."""
    from cobra.io import read_sbml_model
    from cobra.util.solver import linear_reaction_coefficients

    model = read_sbml_model(str(model_path))
    objective = linear_reaction_coefficients(model)
    reactions_path = output / f"{role}_reactions.tsv"
    metabolites_path = output / f"{role}_metabolites.tsv"
    genes_path = output / f"{role}_genes.tsv"
    summary_path = output / f"{role}_model_parameters.tsv"

    write_tsv(
        reactions_path,
        (
            "reaction_id", "name", "subsystem", "equation", "lower_bound",
            "upper_bound", "objective_coefficient", "reversible", "boundary",
            "gpr", "gene_ids", "metabolite_stoichiometry", "annotations",
        ),
        (
            {
                "reaction_id": reaction.id,
                "name": reaction.name or "",
                "subsystem": reaction.subsystem or "",
                "equation": reaction.build_reaction_string(),
                "lower_bound": format(reaction.lower_bound, ".15g"),
                "upper_bound": format(reaction.upper_bound, ".15g"),
                "objective_coefficient": format(objective.get(reaction, 0.0), ".15g"),
                "reversible": str(reaction.lower_bound < 0 < reaction.upper_bound).lower(),
                "boundary": str(reaction.boundary).lower(),
                "gpr": reaction.gene_reaction_rule,
                "gene_ids": ";".join(sorted(gene.id for gene in reaction.genes)),
                "metabolite_stoichiometry": _json({
                    metabolite.id: coefficient for metabolite, coefficient
                    in sorted(reaction.metabolites.items(), key=lambda item: item[0].id)
                }),
                "annotations": _json(reaction.annotation),
            }
            for reaction in sorted(model.reactions, key=lambda item: item.id)
        ),
    )
    write_tsv(
        metabolites_path,
        (
            "metabolite_id", "name", "compartment", "formula", "charge",
            "reaction_count", "reaction_ids", "annotations",
        ),
        (
            {
                "metabolite_id": metabolite.id,
                "name": metabolite.name or "",
                "compartment": metabolite.compartment or "",
                "formula": metabolite.formula or "",
                "charge": "" if metabolite.charge is None else metabolite.charge,
                "reaction_count": len(metabolite.reactions),
                "reaction_ids": ";".join(sorted(r.id for r in metabolite.reactions)),
                "annotations": _json(metabolite.annotation),
            }
            for metabolite in sorted(model.metabolites, key=lambda item: item.id)
        ),
    )
    write_tsv(
        genes_path,
        ("gene_id", "name", "reaction_count", "reaction_ids", "annotations"),
        (
            {
                "gene_id": gene.id,
                "name": gene.name or "",
                "reaction_count": len(gene.reactions),
                "reaction_ids": ";".join(sorted(r.id for r in gene.reactions)),
                "annotations": _json(gene.annotation),
            }
            for gene in sorted(model.genes, key=lambda item: item.id)
        ),
    )

    reactions = list(model.reactions)
    metabolites = list(model.metabolites)
    genes = list(model.genes)
    parameter_rows = [
        ("model_id", model.id, "SBML/COBRA model identifier"),
        ("model_name", model.name or "", "display name"),
        ("reactions", len(reactions), "total reactions"),
        ("metabolites", len(metabolites), "total metabolites"),
        ("genes", len(genes), "total formal genes"),
        ("compartments", _json(model.compartments), "compartment ID-to-name mapping"),
        ("reactions_with_gpr", sum(bool(r.gene_reaction_rule) for r in reactions), "non-empty formal GPR"),
        ("reversible_reactions", sum(r.lower_bound < 0 < r.upper_bound for r in reactions), "bounds cross zero"),
        ("forward_only_reactions", sum(r.lower_bound >= 0 and r.upper_bound > 0 for r in reactions), "forward-capable only"),
        ("reverse_only_reactions", sum(r.lower_bound < 0 and r.upper_bound <= 0 for r in reactions), "reverse-capable only"),
        ("zero_bound_reactions", sum(r.lower_bound == 0 and r.upper_bound == 0 for r in reactions), "closed by default"),
        ("nonzero_bound_reactions", sum(r.lower_bound != 0 or r.upper_bound != 0 for r in reactions), "at least one non-zero bound"),
        ("boundary_reactions", len(model.boundary), "COBRA boundary reactions"),
        ("exchange_reactions", len(model.exchanges), "COBRA exchange reactions"),
        ("demand_reactions", len(model.demands), "COBRA demand reactions"),
        ("sink_reactions", len(model.sinks), "COBRA sink reactions"),
        ("objective_reactions", _json({r.id: c for r, c in objective.items()}), "linear objective coefficients"),
        ("metabolites_with_formula", sum(bool(m.formula) for m in metabolites), "non-empty formula"),
        ("metabolites_with_charge", sum(m.charge is not None for m in metabolites), "defined charge"),
        ("annotated_reactions", sum(bool(r.annotation) for r in reactions), "non-empty annotations"),
        ("annotated_metabolites", sum(bool(m.annotation) for m in metabolites), "non-empty annotations"),
        ("annotated_genes", sum(bool(g.annotation) for g in genes), "non-empty annotations"),
        ("simulation_active_false", sum(str(r.annotation.get("hx308.simulation_active", "true")).lower() == "false" for r in reactions), "explicit candidate-only reactions"),
    ]
    write_tsv(
        summary_path,
        ("parameter", "value", "definition"),
        ({"parameter": key, "value": value, "definition": definition}
         for key, value, definition in parameter_rows),
    )
    return [reactions_path, metabolites_path, genes_path, summary_path]


def validate_sources(root: Path) -> dict[str, Any]:
    repair = read_json(root / PAYLOADS["chemistry_repair_summary"][0])
    decisions = read_tsv(root / PAYLOADS["reaction_chemistry_decisions"][0])
    mnxref = read_json(root / PAYLOADS["mnxref_repair_summary"][0])
    mnxref_rows = read_tsv(root / PAYLOADS["mnxref_repair_candidates"][0])
    full_qa = read_json(root / PAYLOADS["full_genre_sbml_roundtrip"][0])
    simulation_qa = read_json(root / PAYLOADS["simulation_ready_sbml_roundtrip"][0])
    tasks = read_json(root / PAYLOADS["metabolic_tasks_summary"][0])
    memote = read_json(root / PAYLOADS["memote_run_metadata"][0])

    disabled = repair["input_disabled_reactions"]
    if disabled != 1058 or len(decisions) != disabled:
        raise ValueError("Chemistry decision ledger must contain 1,058 rows")
    if len({row["reaction_id"] for row in decisions}) != disabled:
        raise ValueError("Chemistry decision reaction IDs must be unique")
    if len(mnxref_rows) != disabled or mnxref["counts"]["output_rows"] != disabled:
        raise ValueError("MNXref audit must contain one row per disabled reaction")
    if mnxref["policy"]["direction_supported"] is not False:
        raise ValueError("MNXref must not be treated as reaction-direction evidence")
    if full_qa["status"] != "PASS" or simulation_qa["status"] != "PASS":
        raise ValueError("Both SBML/FBC round-trip gates must pass")
    if full_qa["counts"]["reactions"] != repair["full_genre_reactions"]:
        raise ValueError("Full GENRE reaction count does not match repair summary")
    if simulation_qa["counts"]["reactions"] != repair["simulation_ready_reactions"]:
        raise ValueError("Simulation-ready reaction count does not match repair summary")
    expected_tasks = {"PASS": 10, "FAIL": 0, "NOT_CONFIGURED": 7, "ERROR": 0}
    if tasks["status_counts"] != expected_tasks:
        raise ValueError("Unexpected metabolic-task result counts")
    simulation_sbml = root / PAYLOADS["simulation_ready_sbml"][0]
    full_sbml = root / PAYLOADS["full_genre_sbml"][0]
    if sha256(simulation_sbml) != simulation_qa["model_sha256"]:
        raise ValueError("Simulation-ready SBML hash does not match round-trip QA")
    if sha256(simulation_sbml) != memote["model_sha256"]:
        raise ValueError("Simulation-ready SBML hash does not match MEMOTE metadata")
    if sha256(full_sbml) != full_qa["model_sha256"]:
        raise ValueError("Full GENRE SBML hash does not match round-trip QA")
    return {
        "repair": repair, "mnxref": mnxref, "full_qa": full_qa,
        "simulation_qa": simulation_qa, "tasks": tasks, "memote": memote,
    }


def _artifact(path: Path, relative: str, generated_source: str) -> dict[str, Any]:
    return {
        "path": relative,
        "sha256": sha256(path),
        "bytes": path.stat().st_size,
        "generated_source": generated_source,
    }


def publish_bundle(
    root: Path, output: Path, *, export_parameters: bool = True
) -> dict[str, Any]:
    evidence = validate_sources(root)
    artifacts: dict[str, dict[str, Any]] = {}
    for role, (source_relative, destination_relative) in PAYLOADS.items():
        source = root / source_relative
        if not source.is_file():
            raise FileNotFoundError(source)
        destination = output / destination_relative
        atomic_copy(source, destination)
        artifacts[role] = _artifact(destination, destination_relative, source_relative)

    if export_parameters:
        for role, sbml_role in (
            ("full_genre", "full_genre_sbml"),
            ("simulation_ready", "simulation_ready_sbml"),
        ):
            paths = export_model_tables(
                output / artifacts[sbml_role]["path"], role, output / "tables"
            )
            for path in paths:
                key = path.stem
                relative = path.relative_to(output).as_posix()
                artifacts[key] = _artifact(
                    path, relative, artifacts[sbml_role]["path"]
                )

    repair = evidence["repair"]
    memote = evidence["memote"]
    manifest = {
        "model_version": "iHX308 v0.1 Stage 1.1",
        "status": "chemistry_repair_draft_not_release_accepted",
        "source_commit": "7158597d7a4ea72598e123d8b68020d3dec77dfc",
        "model_roles": {
            "full_genre": {
                "path": artifacts["full_genre_sbml"]["path"],
                "purpose": "high-recall knowledgebase retaining unresolved candidates",
                "counts": evidence["full_qa"]["counts"],
            },
            "simulation_ready_gem": {
                "path": artifacts["simulation_ready_sbml"]["path"],
                "purpose": "formal FBA/MEMOTE target excluding 1,058 unaccepted reactions",
                "counts": evidence["simulation_qa"]["counts"],
            },
        },
        "chemistry_repair": {
            "input_disabled_reactions": repair["input_disabled_reactions"],
            "chemistry_repaired": repair["chemistry_repaired"],
            "chemistry_resolved_redundant": repair["chemistry_resolved_redundant"],
            "unresolved_retained_in_full_genre": repair["decision_counts"]["unresolved_retained_disabled"],
            "validated_and_reactivated": repair["validated_and_reactivated"],
        },
        "qa": {
            "sbml_roundtrip": "PASS",
            "metabolic_tasks": evidence["tasks"]["status_counts"],
            "required_task_gate": evidence["tasks"]["required_task_gate"],
            "memote_version": memote["versions"]["memote"],
            "memote_total_score": memote["memote_total_score"],
            "mnxref_exact_undirected_matches": evidence["mnxref"]["counts"]["exact_undirected_equation_matches"],
        },
        "artifacts": artifacts,
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repository-root", type=Path, default=ROOT)
    parser.add_argument("--output-directory", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    manifest = publish_bundle(args.repository_root.resolve(), args.output_directory.resolve())
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
