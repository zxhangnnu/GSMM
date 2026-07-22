"""HX-308 ecGSMM build pipeline with explicit provenance tables."""

from __future__ import annotations

import csv
from collections import Counter
from dataclasses import asdict, replace
from datetime import date
from hashlib import sha256
import json
from pathlib import Path
import platform
from typing import Iterable, Mapping, Sequence

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import cobra
from cobra.io import read_sbml_model, write_sbml_model
import libsbml

from .construction import (
    EnzymeConstraintBuilder,
    ProteinParameter,
    ReactionParameter,
    gpr_to_dnf,
)
from .kinetics import BrendaDatabase, KcatSelection


def file_sha256(path: str | Path) -> str:
    digest = sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sequence_mw(sequence: str) -> tuple[float, str]:
    clean = sequence.rstrip("*").upper()
    try:
        return ProteinAnalysis(clean).molecular_weight(), "calculated_full_length_sequence"
    except ValueError:
        known = "".join(residue for residue in clean if residue in "ACDEFGHIKLMNPQRSTVWY")
        if not known:
            raise ValueError("Protein has no standard amino-acid residues")
        known_mw = ProteinAnalysis(known).molecular_weight()
        unknown_count = len(clean) - len(known)
        return known_mw + 110.0 * unknown_count, "estimated_unknown_residue_110_da"


def load_proteins(path: str | Path) -> dict[str, ProteinParameter]:
    proteins: dict[str, ProteinParameter] = {}
    for record in SeqIO.parse(path, "fasta"):
        sequence = str(record.seq)
        mw, status = _sequence_mw(sequence)
        proteins[record.id] = ProteinParameter(
            gene_id=record.id,
            molecular_weight_da=mw,
            sequence_sha256=sha256(sequence.encode("ascii")).hexdigest(),
            readiness="provisional",
            readiness_reason="sequence_available_not_in_frozen_ec_readiness_catalog",
            mw_status=status,
        )
    return proteins


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def apply_readiness(
    proteins: Mapping[str, ProteinParameter], readiness_paths: Sequence[str | Path]
) -> dict[str, ProteinParameter]:
    states: dict[str, list[tuple[str, str]]] = {}
    for raw_path in readiness_paths:
        path = Path(raw_path)
        for row in _read_tsv(path):
            gene_id = row["gene_id"]
            raw = row.get("enzyme_constraint_ready", "").strip().casefold()
            if raw in {"true", "yes"}:
                states.setdefault(gene_id, []).append(("ready", str(path)))
            elif raw in {"false", "no"}:
                reason = row.get("reason") or row.get("constraint_blocker") or str(path)
                states.setdefault(gene_id, []).append(("blocked", reason))

    updated: dict[str, ProteinParameter] = {}
    for gene_id, protein in proteins.items():
        calls = states.get(gene_id, [])
        if any(state == "blocked" for state, _ in calls):
            reasons = sorted({reason for state, reason in calls if state == "blocked"})
            updated[gene_id] = replace(
                protein,
                readiness="blocked",
                readiness_reason=";".join(reasons),
            )
        elif any(state == "ready" for state, _ in calls):
            updated[gene_id] = replace(
                protein,
                readiness="ready",
                readiness_reason="frozen_stage1_ec_readiness_pass",
            )
        else:
            updated[gene_id] = protein
    return updated


def _list_annotation(value: object) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str):
        return tuple(part for part in value.split(";") if part)
    if isinstance(value, Iterable):
        return tuple(str(part) for part in value if str(part))
    return (str(value),)


def _substrate_names(reaction: cobra.Reaction, direction: str) -> tuple[str, ...]:
    sign = -1 if direction == "forward" else 1
    return tuple(
        sorted(
            {
                metabolite.name or metabolite.id
                for metabolite, coefficient in reaction.metabolites.items()
                if coefficient * sign > 0
            }
        )
    )


def _selection_for(
    database: BrendaDatabase,
    reaction: cobra.Reaction,
    direction: str,
    config: Mapping[str, object],
) -> KcatSelection:
    ec_numbers = _list_annotation(reaction.annotation.get("ec-code"))
    category = "transport" if reaction.annotation.get("sbo") == "SBO:0000185" else "biochemical"
    defaults = config["kcat_defaults_s"][category]
    return database.select(
        ec_numbers,
        _substrate_names(reaction, direction),
        default_value_s=float(defaults["mid"]),
        default_lower_s=float(defaults["low"]),
        default_upper_s=float(defaults["high"]),
        default_category=f"provisional_{category}_default",
    )


def prepare_parameters(
    model: cobra.Model,
    proteins: Mapping[str, ProteinParameter],
    database: BrendaDatabase,
    config: Mapping[str, object],
    ml_consensus: Mapping[str, Mapping[str, str]] | None = None,
) -> tuple[
    list[ReactionParameter],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    parameters: list[ReactionParameter] = []
    readiness_rows: list[dict[str, object]] = []
    candidate_rows: list[dict[str, object]] = []
    applicable_sbo = {"SBO:0000176", "SBO:0000185"}

    for reaction in model.reactions:
        if not reaction.gene_reaction_rule or reaction.annotation.get("sbo") not in applicable_sbo:
            readiness_rows.append(
                {
                    "reaction_id": reaction.id,
                    "classification": "not_applicable",
                    "parameterisation_status": "not_applicable",
                    "reason": "no_GPR_or_non_enzymatic_SBO",
                }
            )
            continue
        if reaction.annotation.get("hx308.enzyme_constraint_status", "").startswith("blocked"):
            readiness_rows.append(
                {
                    "reaction_id": reaction.id,
                    "classification": "enzymatic",
                    "parameterisation_status": "blocked",
                    "reason": reaction.annotation["hx308.enzyme_constraint_status"],
                }
            )
            continue
        try:
            branches = gpr_to_dnf(reaction.gene_reaction_rule)
        except (SyntaxError, ValueError) as exc:
            readiness_rows.append(
                {
                    "reaction_id": reaction.id,
                    "classification": "enzymatic",
                    "parameterisation_status": "blocked",
                    "reason": f"unparseable_GPR:{exc}",
                }
            )
            continue
        usable = []
        blocked = []
        for branch in branches:
            unavailable = [
                gene
                for gene in branch
                if gene not in proteins or proteins[gene].readiness == "blocked"
            ]
            if unavailable:
                blocked.append((branch, unavailable))
            else:
                usable.append(branch)
        status = "ready" if usable and all(
            proteins[gene].readiness == "ready" for branch in usable for gene in branch
        ) else "provisional"
        if not usable:
            status = "blocked"
        readiness_rows.append(
            {
                "reaction_id": reaction.id,
                "classification": "transport"
                if reaction.annotation.get("sbo") == "SBO:0000185"
                else "enzymatic",
                "parameterisation_status": status,
                "reason": (
                    "all_GPR_branches_blocked"
                    if not usable
                    else f"usable_branches={len(usable)};blocked_branches={len(blocked)}"
                ),
            }
        )
        for direction, allowed in (
            ("forward", reaction.upper_bound > 0),
            ("reverse", reaction.lower_bound < 0),
        ):
            if not allowed or not usable:
                continue
            selection = _selection_for(database, reaction, direction, config)
            candidate_rows.append(
                {
                    "reaction_id": reaction.id,
                    "direction": direction,
                    **asdict(selection),
                    "substrate_names": ";".join(_substrate_names(reaction, direction)),
                }
            )
            ec_numbers = _list_annotation(reaction.annotation.get("ec-code"))
            for index, branch in enumerate(usable, start=1):
                prediction_id = f"{reaction.id}:{direction}:E{index:03d}"
                selected_value = selection.value_s
                selected_lower = selection.lower_s
                selected_upper = selection.upper_s
                selected_source = selection.source_category
                selected_rule = selection.selection_rule
                selected_count = selection.candidate_count
                override = (ml_consensus or {}).get(prediction_id)
                if (
                    selection.source_category == "provisional_biochemical_default"
                    and override is not None
                    and str(override.get("selection_status", "")).startswith("selected_")
                ):
                    selected_value = float(override["kcat_consensus_s"])
                    selected_lower = float(override["kcat_lower_s"])
                    selected_upper = float(override["kcat_upper_s"])
                    models = tuple(
                        part for part in override.get("models", "").split("+") if part
                    )
                    selected_source = (
                        "ml_kcat_correlated_two_model_consensus"
                        if len(models) == 2
                        else "ml_kcat_single_model"
                    )
                    selected_rule = (
                        "frozen_log10_median_and_uncertainty_envelope"
                        if len(models) == 2
                        else "frozen_single_model_point_and_interval"
                    )
                    selected_count = len(models)
                parameters.append(
                    ReactionParameter(
                        base_reaction_id=reaction.id,
                        direction=direction,
                        enzyme_index=index,
                        genes=branch,
                        kcat_s=selected_value,
                        kcat_lower_s=selected_lower,
                        kcat_upper_s=selected_upper,
                        ec_numbers=ec_numbers,
                        source_category=selected_source,
                        selection_rule=selected_rule,
                        candidate_count=selected_count,
                    )
                )
    return parameters, readiness_rows, candidate_rows


def write_tsv(path: Path, rows: Sequence[Mapping[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            serialised = {
                key: ";".join(str(item) for item in value)
                if isinstance(value, (tuple, list))
                else value
                for key, value in row.items()
            }
            writer.writerow(serialised)


def canonicalize_sbml_group_members(path: Path) -> None:
    """Sort SBML Group members so output is stable across hash seeds."""

    document = libsbml.readSBMLFromFile(str(path))
    if document.getModel() is None:
        raise ValueError(f"Cannot canonicalize invalid SBML: {path}")
    groups_plugin = document.getModel().getPlugin("groups")
    if groups_plugin is None:
        return
    for group in groups_plugin.getListOfGroups():
        references = []
        for member in group.getListOfMembers():
            if member.isSetIdRef():
                references.append(("idRef", member.getIdRef()))
            elif member.isSetMetaIdRef():
                references.append(("metaIdRef", member.getMetaIdRef()))
            else:
                raise ValueError(
                    f"Group {group.getId()} contains a member without an object reference"
                )
        while group.getNumMembers():
            group.removeMember(group.getNumMembers() - 1)
        for reference_type, value in sorted(references):
            member = group.createMember()
            result = (
                member.setIdRef(value)
                if reference_type == "idRef"
                else member.setMetaIdRef(value)
            )
            if result != libsbml.LIBSBML_OPERATION_SUCCESS:
                raise ValueError(
                    f"Failed to restore {reference_type}={value} in group {group.getId()}"
                )
    if libsbml.writeSBMLToFile(document, str(path)) != 1:
        raise OSError(f"Failed to write canonicalized SBML: {path}")


def build_bundle(
    *,
    config_path: str | Path,
    base_model_path: str | Path,
    protein_fasta_path: str | Path,
    brenda_path: str | Path,
    readiness_paths: Sequence[str | Path],
    framework_registry_path: str | Path,
    ml_consensus_path: str | Path | None = None,
    output_model_path: str | Path,
    report_dir: str | Path,
) -> dict[str, object]:
    config_path = Path(config_path)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    base_model_path = Path(base_model_path)
    protein_fasta_path = Path(protein_fasta_path)
    brenda_path = Path(brenda_path)
    readiness_paths = [Path(path) for path in readiness_paths]
    framework_registry_path = Path(framework_registry_path)
    ml_consensus_path = Path(ml_consensus_path) if ml_consensus_path else None
    output_model_path = Path(output_model_path)
    report_dir = Path(report_dir)
    report_dir.mkdir(parents=True, exist_ok=True)
    output_model_path.parent.mkdir(parents=True, exist_ok=True)
    repository_root = config_path.resolve().parents[1]

    def manifest_path(path: Path) -> str:
        try:
            return str(path.resolve().relative_to(repository_root))
        except ValueError:
            return str(path.resolve())

    base_model = read_sbml_model(str(base_model_path))
    all_proteins = apply_readiness(load_proteins(protein_fasta_path), readiness_paths)
    database = BrendaDatabase.from_gecko_file(brenda_path)
    ml_consensus_rows = (
        _read_tsv(ml_consensus_path) if ml_consensus_path is not None else []
    )
    ml_consensus = {
        row["prediction_id"]: row for row in ml_consensus_rows
    }
    parameters, readiness_rows, candidate_rows = prepare_parameters(
        base_model, all_proteins, database, config, ml_consensus
    )
    used_gene_ids = sorted({gene for parameter in parameters for gene in parameter.genes})
    used_proteins = {gene: all_proteins[gene] for gene in used_gene_ids}
    pool = config["protein_pool_scenarios"][config["canonical_scenario"]]
    pool_bound = (
        float(pool["total_protein_g_per_gdw"])
        * float(pool["metabolic_fraction"])
        * float(pool["saturation_factor"])
    )
    builder = EnzymeConstraintBuilder(
        base_model,
        used_proteins,
        parameters,
        protein_pool_bound_g_gdw=pool_bound,
        model_id=config["model_id"],
    )
    result = builder.build()
    write_sbml_model(result.model, str(output_model_path))
    canonicalize_sbml_group_members(output_model_path)

    protein_rows = [asdict(used_proteins[gene]) for gene in used_gene_ids]
    selected_rows = [asdict(parameter) for parameter in parameters]
    mapping_rows = []
    for parameter in parameters:
        for gene in parameter.genes:
            protein = used_proteins[gene]
            mapping_rows.append(
                {
                    "gene_id": gene,
                    "protein_id": f"prot_{gene}",
                    "protein_sequence_sha256": protein.sequence_sha256,
                    "reaction_id": parameter.base_reaction_id,
                    "reaction_direction": parameter.direction,
                    "gpr": base_model.reactions.get_by_id(
                        parameter.base_reaction_id
                    ).gene_reaction_rule,
                    "enzyme_entity_id": (
                        f"{parameter.base_reaction_id}_{parameter.direction}"
                        f"_E{parameter.enzyme_index:03d}"
                    ),
                    "isozyme_group": parameter.enzyme_index,
                    "complex_id": (
                        f"complex_{parameter.base_reaction_id}_{parameter.direction}"
                        f"_E{parameter.enzyme_index:03d}"
                    )
                    if len(parameter.genes) > 1
                    else "",
                    "subunit_stoichiometry": 1,
                    "ec_number": ";".join(parameter.ec_numbers),
                    "ec_alternatives": "",
                    "ec_score": "inherited_stage1_reaction_specific",
                    "ec_status": "exact" if parameter.ec_numbers else "missing",
                    "compartment": ";".join(
                        sorted(base_model.reactions.get_by_id(parameter.base_reaction_id).compartments)
                    ),
                    "evidence_level": protein.readiness,
                    "parameterisation_status": "provisional_parameterized",
                    "reason": parameter.source_category,
                }
            )

    complex_rows = [
        {
            "complex_id": (
                f"complex_{parameter.base_reaction_id}_{parameter.direction}"
                f"_E{parameter.enzyme_index:03d}"
            ),
            "base_reaction_id": parameter.base_reaction_id,
            "direction": parameter.direction,
            "enzyme_index": parameter.enzyme_index,
            "subunit_gene_ids": ";".join(parameter.genes),
            "subunit_stoichiometry": ";".join(
                f"{gene}:1" for gene in parameter.genes
            ),
            "stoichiometry_status": "provisional_unit_per_GPR_AND_leaf",
        }
        for parameter in parameters
        if len(parameter.genes) > 1
    ]
    consensus_rows = [
        {
            "base_reaction_id": parameter.base_reaction_id,
            "direction": parameter.direction,
            "enzyme_index": parameter.enzyme_index,
            "kcat_consensus_s": parameter.kcat_s,
            "kcat_lower_s": parameter.kcat_lower_s,
            "kcat_upper_s": parameter.kcat_upper_s,
            "consensus_method": (
                "frozen_ML_consensus_policy"
                if parameter.source_category.startswith("ml_kcat_")
                else "BRENDA_hierarchy_or_declared_default"
            ),
            "source_category": parameter.source_category,
            "candidate_count": parameter.candidate_count,
            "ml_prediction_status": (
                "integrated"
                if parameter.source_category.startswith("ml_kcat_")
                else "not_selected_or_not_applicable"
            ),
        }
        for parameter in parameters
    ]
    brenda_sha256 = file_sha256(brenda_path)
    ml_consensus_sha256 = (
        file_sha256(ml_consensus_path) if ml_consensus_path is not None else ""
    )
    provenance_rows = [
        {
            "parameter_id": (
                f"{parameter.base_reaction_id}:{parameter.direction}:"
                f"E{parameter.enzyme_index:03d}:kcat"
            ),
            "parameter_type": "kcat_s",
            "value": parameter.kcat_s,
            "lower": parameter.kcat_lower_s,
            "upper": parameter.kcat_upper_s,
            "source_category": parameter.source_category,
            "selection_rule": parameter.selection_rule,
            "candidate_count": parameter.candidate_count,
            "source_file": str(ml_consensus_path)
            if parameter.source_category.startswith("ml_kcat_")
            else str(brenda_path),
            "source_sha256": ml_consensus_sha256
            if parameter.source_category.startswith("ml_kcat_")
            else brenda_sha256,
            "status": "provisional_parameterized",
        }
        for parameter in parameters
    ]
    blocked_rows = [
        row for row in readiness_rows if row["parameterisation_status"] == "blocked"
    ]
    blocked_rows.extend(
        {
            "reaction_id": row["reaction_id"],
            "classification": "enzymatic",
            "parameterisation_status": "blocked",
            "reason": (
                f"builder_skip:{row['reason']};direction={row['direction']};"
                f"enzyme_index={row['enzyme_index']};genes={row['genes']}"
            ),
        }
        for row in result.skipped
    )

    write_tsv(report_dir / "protein_molecular_weights.tsv", protein_rows)
    write_tsv(report_dir / "enzyme_constraint_readiness.tsv", readiness_rows)
    write_tsv(report_dir / "enzyme_reaction_mapping.tsv", mapping_rows)
    write_tsv(report_dir / "enzyme_complexes.tsv", complex_rows)
    write_tsv(report_dir / "kcat_candidates.tsv", candidate_rows)
    write_tsv(report_dir / "kcat_selected.tsv", selected_rows)
    write_tsv(report_dir / "kcat_model_consensus.tsv", consensus_rows)
    write_tsv(report_dir / "parameter_provenance.tsv", provenance_rows)
    write_tsv(report_dir / "base_to_ec_reaction_crosswalk.tsv", list(result.crosswalk))
    write_tsv(report_dir / "enzyme_usage_registry.tsv", list(result.usage_registry))
    write_tsv(report_dir / "blocked_parameterisation.tsv", blocked_rows)

    protein_pool_config = {
        "canonical_scenario": config["canonical_scenario"],
        "scenarios": config["protein_pool_scenarios"],
        "literature_sources": config["protein_pool_evidence"],
        "status": "provisional_literature_bracket_pending_HX308_measurement",
        "formula": "total_protein_g_per_gdw * metabolic_fraction * saturation_factor",
    }
    (report_dir / "protein_pool_config.json").write_text(
        json.dumps(protein_pool_config, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    readiness_counts = Counter(
        str(row["parameterisation_status"]) for row in readiness_rows
    )
    source_counts = Counter(parameter.source_category for parameter in parameters)

    manifest = {
        "schema_version": config.get(
            "manifest_schema_version", "hx308-ecgsmm-v0.4-provisional-1"
        ),
        "status": "provisional_parameterized",
        "freeze_date": date.today().isoformat(),
        "model_id": result.model.id,
        "build_config": {
            "path": manifest_path(config_path),
            "sha256": file_sha256(config_path),
        },
        "readiness_inputs": [
            {
                "path": manifest_path(path),
                "sha256": file_sha256(path),
            }
            for path in readiness_paths
        ],
        "ec_framework_registry": {
            "path": manifest_path(framework_registry_path),
            "sha256": file_sha256(framework_registry_path),
        },
        "canonical_scenario": config["canonical_scenario"],
        "protein_pool_bound_g_per_gdw": pool_bound,
        "base_model": {
            "path": manifest_path(base_model_path),
            "sha256": file_sha256(base_model_path),
            "reactions": len(base_model.reactions),
            "metabolites": len(base_model.metabolites),
            "genes": len(base_model.genes),
        },
        "protein_fasta": {
            "path": manifest_path(protein_fasta_path),
            "sha256": file_sha256(protein_fasta_path),
            "sequences": len(all_proteins),
        },
        "brenda_snapshot": {
            "path": manifest_path(brenda_path),
            "sha256": brenda_sha256,
            "records": len(database.records),
        },
        "ml_kcat_consensus": {
            "path": manifest_path(ml_consensus_path)
            if ml_consensus_path is not None
            else None,
            "sha256": ml_consensus_sha256 or None,
            "audited_rows": len(ml_consensus_rows),
            "integrated_parameter_rows": sum(
                parameter.source_category.startswith("ml_kcat_")
                for parameter in parameters
            ),
        },
        "output": {
            "path": manifest_path(output_model_path),
            "sha256": file_sha256(output_model_path),
            "reactions": len(result.model.reactions),
            "metabolites": len(result.model.metabolites),
            "genes": len(result.model.genes),
            "parameterized_enzyme_directions": len(parameters),
            "shared_direction_capacity_arms": len(
                {
                    (parameter.base_reaction_id, parameter.direction)
                    for parameter in parameters
                }
            ),
            "protein_entities": len(used_proteins),
        },
        "parameterisation_summary": {
            "readiness_status_counts": dict(sorted(readiness_counts.items())),
            "kcat_source_category_counts": dict(sorted(source_counts.items())),
            "blocked_reactions": len(blocked_rows),
            "complex_parameter_rows": len(complex_rows),
        },
        "environment": {
            "python": platform.python_version(),
            "cobra": cobra.__version__,
            "solver": str(result.model.solver.interface),
        },
        "declared_gaps": [
            "no_HX308_total_protein_measurement; literature-derived scenarios used",
            "no_absolute_proteomics; all constrained proteins share a common pool",
            "no_13C_MFA_payload present in intake directory",
            "no_quantitative_independent_ecGSMM_validation_dataset",
            "complex subunit stoichiometry assumed one per Boolean AND leaf",
            "ML kcat predictions do not overwrite BRENDA-selected values",
        ],
    }
    manifest_path = report_dir / "manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return manifest
