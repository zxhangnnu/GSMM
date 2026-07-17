"""Construct an HX-308 Stage 1 draft from chemistry and accepted GPR decisions.

The reference model contributes reactions, metabolites and compartments only.
Every reference gene rule is removed before HX-308 evidence is evaluated.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from gsmm.model_build.annotations import (
    AnnotationEvidencePaths,
    enrich_stage1_annotations,
    write_annotation_enrichment_report,
)
from gsmm.qa.sbml import audit_sbml_fbc_roundtrip, sha256_file, write_json
from gsmm.qa.tasks import close_all_uptake


ACCEPTED_EVIDENCE_GRADES = {"A_curated", "B_supported"}
NON_ACCEPTED_STATES = {"candidate", "unresolved", "rejected", "pending", "awaiting_reaction_mapping"}
SBML_SID = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
DECISION_FIELDS = (
    "decision_id", "reaction_id", "proposed_gpr", "acceptance_state", "evidence_grade",
    "decision_source", "evidence_refs", "curator", "notes",
)
OVERRIDE_FIELDS = (
    "override_id", "reaction_id", "accepted_gpr", "acceptance_state", "evidence_grade",
    "override_type", "traceable_alias_ids", "evidence_refs", "curator", "notes",
)
DEPENDENCY_FIELDS = (
    "dependency_id", "reaction_id", "gene_id", "dependency_type", "acceptance_state",
    "evidence_grade", "evidence_refs", "curator", "notes",
)
ALIAS_FIELDS = (
    "alias_id", "parent_gene_id", "alias_type", "validation_state", "usage_policy",
    "evidence_refs", "notes",
)
MEDIA_FIELDS = (
    "medium_id", "exchange_reaction_id", "lower_bound", "upper_bound", "mapping_status",
    "component_class", "source", "notes",
)


class BuildInputError(ValueError):
    """Raised before model output when an evidence gate is violated."""


@dataclass(frozen=True)
class AcceptedDecision:
    record_id: str
    reaction_id: str
    gpr: str
    evidence_grade: str
    source_type: str
    evidence_refs: str
    curator: str
    notes: str
    traceable_alias_ids: tuple[str, ...] = ()


def read_tsv(path: Path, expected_fields: Iterable[str]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != list(expected_fields):
            raise BuildInputError(
                f"Unexpected columns in {path}; expected={list(expected_fields)}, observed={reader.fieldnames}"
            )
        return [{key: value.strip() for key, value in row.items()} for row in reader]


def read_frozen_gene_ids(protein_fasta: Path) -> set[str]:
    gene_ids = []
    for line in protein_fasta.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            gene_ids.append(line[1:].split()[0])
    if not gene_ids or len(gene_ids) != len(set(gene_ids)):
        raise BuildInputError("Frozen protein FASTA must contain non-empty unique IDs")
    return set(gene_ids)


def parse_gpr(rule: str) -> set[str]:
    from cobra.core.gene import GPR

    if not rule.strip():
        raise BuildInputError("Accepted GPR cannot be empty")
    try:
        parsed = GPR.from_string(rule)
    except Exception as error:
        raise BuildInputError(f"Invalid GPR {rule!r}: {type(error).__name__}: {error}") from error
    canonical = str(parsed)
    if not canonical or "UNRESOLVED" in rule.upper():
        raise BuildInputError(f"Invalid or unresolved accepted GPR: {rule!r}")
    return set(parsed.genes)


def validate_gpr(rule: str, frozen_gene_ids: set[str], *, record_id: str) -> set[str]:
    genes = parse_gpr(rule)
    missing = sorted(genes - frozen_gene_ids)
    if missing:
        raise BuildInputError(
            f"{record_id}: GPR contains genes absent from frozen HX-308 set: {missing}"
        )
    return genes


def read_aliases(path: Path, frozen_gene_ids: set[str]) -> dict[str, dict[str, str]]:
    aliases = {}
    for row in read_tsv(path, ALIAS_FIELDS):
        if not row["alias_id"] or row["alias_id"] in aliases:
            raise BuildInputError(f"Duplicate/empty alias_id in {path}: {row['alias_id']!r}")
        if row["parent_gene_id"] not in frozen_gene_ids:
            raise BuildInputError(f"Alias {row['alias_id']} has non-frozen parent {row['parent_gene_id']}")
        aliases[row["alias_id"]] = row
    return aliases


def collect_decisions(
    decision_path: Path,
    override_path: Path,
    aliases: dict[str, dict[str, str]],
    frozen_gene_ids: set[str],
) -> tuple[list[AcceptedDecision], list[dict[str, str]]]:
    accepted: list[AcceptedDecision] = []
    unresolved: list[dict[str, str]] = []
    seen_record_ids: set[str] = set()
    for row in read_tsv(decision_path, DECISION_FIELDS):
        state = row["acceptance_state"].lower()
        if not row["decision_id"] or row["decision_id"] in seen_record_ids:
            raise BuildInputError(f"Duplicate/empty decision_id: {row['decision_id']!r}")
        seen_record_ids.add(row["decision_id"])
        if state not in {"accepted"} | NON_ACCEPTED_STATES:
            raise BuildInputError(f"{row['decision_id']}: unknown acceptance_state {row['acceptance_state']!r}")
        if state != "accepted":
            unresolved.append({
                "record_type": "gpr_decision", "record_id": row["decision_id"],
                "reaction_id": row["reaction_id"], "acceptance_state": row["acceptance_state"],
                "evidence_grade": row["evidence_grade"], "proposed_gpr": row["proposed_gpr"],
                "reason": row["notes"] or "not explicitly accepted",
            })
            continue
        if row["evidence_grade"] not in ACCEPTED_EVIDENCE_GRADES:
            raise BuildInputError(
                f"{row['decision_id']}: accepted decision has disallowed evidence grade {row['evidence_grade']!r}"
            )
        if not row["curator"] or not row["evidence_refs"]:
            raise BuildInputError(f"{row['decision_id']}: accepted decision requires curator and evidence_refs")
        validate_gpr(row["proposed_gpr"], frozen_gene_ids, record_id=row["decision_id"])
        accepted.append(AcceptedDecision(
            row["decision_id"], row["reaction_id"], row["proposed_gpr"], row["evidence_grade"],
            row["decision_source"], row["evidence_refs"], row["curator"], row["notes"],
        ))
    for row in read_tsv(override_path, OVERRIDE_FIELDS):
        state = row["acceptance_state"].lower()
        if not row["override_id"] or row["override_id"] in seen_record_ids:
            raise BuildInputError(f"Duplicate/empty override_id: {row['override_id']!r}")
        seen_record_ids.add(row["override_id"])
        if state not in {"accepted"} | NON_ACCEPTED_STATES:
            raise BuildInputError(f"{row['override_id']}: unknown acceptance_state {row['acceptance_state']!r}")
        if state != "accepted":
            unresolved.append({
                "record_type": "lipid_override", "record_id": row["override_id"],
                "reaction_id": row["reaction_id"], "acceptance_state": row["acceptance_state"],
                "evidence_grade": row["evidence_grade"], "proposed_gpr": row["accepted_gpr"],
                "reason": row["notes"] or "not explicitly accepted",
            })
            continue
        if row["evidence_grade"] not in ACCEPTED_EVIDENCE_GRADES:
            raise BuildInputError(f"{row['override_id']}: invalid accepted evidence grade")
        validate_gpr(row["accepted_gpr"], frozen_gene_ids, record_id=row["override_id"])
        alias_ids = tuple(item for item in row["traceable_alias_ids"].split(";") if item)
        unknown_aliases = sorted(set(alias_ids) - set(aliases))
        if unknown_aliases:
            raise BuildInputError(f"{row['override_id']}: unknown traceable aliases {unknown_aliases}")
        for alias_id in alias_ids:
            if aliases[alias_id]["usage_policy"] != "metadata_only_until_gene_set_revision":
                raise BuildInputError(f"{row['override_id']}: unsupported alias usage policy for {alias_id}")
            if alias_id in parse_gpr(row["accepted_gpr"]):
                raise BuildInputError(f"{row['override_id']}: alias {alias_id} cannot be an SBML GPR leaf")
        if not row["curator"] or not row["evidence_refs"]:
            raise BuildInputError(f"{row['override_id']}: accepted override requires curator and evidence_refs")
        accepted.append(AcceptedDecision(
            row["override_id"], row["reaction_id"], row["accepted_gpr"], row["evidence_grade"],
            f"manual_lipid_override:{row['override_type']}", row["evidence_refs"], row["curator"],
            row["notes"], alias_ids,
        ))
    return accepted, unresolved


def validate_dependencies(
    path: Path,
    frozen_gene_ids: set[str],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    accepted = []
    unresolved = []
    seen_ids: set[str] = set()
    for row in read_tsv(path, DEPENDENCY_FIELDS):
        state = row["acceptance_state"].lower()
        if not row["dependency_id"] or row["dependency_id"] in seen_ids:
            raise BuildInputError(f"Duplicate/empty dependency_id: {row['dependency_id']!r}")
        seen_ids.add(row["dependency_id"])
        if state not in {"accepted"} | NON_ACCEPTED_STATES:
            raise BuildInputError(f"{row['dependency_id']}: unknown acceptance_state {row['acceptance_state']!r}")
        if state != "accepted":
            unresolved.append({
                "record_type": "enzyme_dependency", "record_id": row["dependency_id"],
                "reaction_id": row["reaction_id"], "acceptance_state": row["acceptance_state"],
                "evidence_grade": row["evidence_grade"], "proposed_gpr": "",
                "reason": row["notes"] or "dependency not accepted",
            })
            continue
        if row["gene_id"] not in frozen_gene_ids:
            raise BuildInputError(f"Dependency {row['dependency_id']} has non-frozen gene {row['gene_id']}")
        if row["evidence_grade"] not in ACCEPTED_EVIDENCE_GRADES:
            raise BuildInputError(f"Dependency {row['dependency_id']} has invalid evidence grade")
        if not row["curator"] or not row["evidence_refs"]:
            raise BuildInputError(f"Dependency {row['dependency_id']} requires curator/evidence_refs")
        accepted.append(row)
    return accepted, unresolved


def clear_template_gprs(model: object) -> dict[str, object]:
    from cobra.manipulation.delete import remove_genes

    template_gene_ids = sorted(gene.id for gene in model.genes)
    reactions_with_template_gpr = sum(bool(reaction.gene_reaction_rule) for reaction in model.reactions)
    remove_genes(model, list(model.genes), remove_reactions=False)
    if model.genes or any(reaction.gene_reaction_rule for reaction in model.reactions):
        raise BuildInputError("Failed to remove every template gene and GPR")
    return {
        "template_gene_count_removed": len(template_gene_ids),
        "template_reactions_with_gpr_cleared": reactions_with_template_gpr,
        "template_gene_id_sha256": hashlib.sha256("\n".join(template_gene_ids).encode()).hexdigest(),
    }


def scaffold_structure(model: object) -> dict[str, object]:
    """Freeze component IDs and stoichiometry independently of GPR annotations."""
    reactions = []
    for reaction in sorted(model.reactions, key=lambda item: item.id):
        stoichiometry = ";".join(
            f"{metabolite.id}:{coefficient:.17g}"
            for metabolite, coefficient in sorted(reaction.metabolites.items(), key=lambda item: item[0].id)
        )
        reactions.append(f"{reaction.id}|{reaction.lower_bound:.17g}|{reaction.upper_bound:.17g}|{stoichiometry}")
    return {
        "reaction_count": len(model.reactions),
        "metabolite_count": len(model.metabolites),
        "compartment_count": len(model.compartments),
        "reaction_ids_sha256": hashlib.sha256(
            "\n".join(sorted(reaction.id for reaction in model.reactions)).encode()
        ).hexdigest(),
        "metabolite_ids_sha256": hashlib.sha256(
            "\n".join(sorted(metabolite.id for metabolite in model.metabolites)).encode()
        ).hexdigest(),
        "compartment_ids_sha256": hashlib.sha256(
            "\n".join(sorted(model.compartments)).encode()
        ).hexdigest(),
        "stoichiometry_and_bounds_sha256": hashlib.sha256("\n".join(reactions).encode()).hexdigest(),
    }


def _apply_decisions(model: object, accepted: list[AcceptedDecision]) -> list[dict[str, str]]:
    if not accepted:
        raise BuildInputError("Zero accepted GPR decisions: refusing to emit a model artifact")
    by_reaction: dict[str, AcceptedDecision] = {}
    for decision in accepted:
        if not decision.reaction_id:
            raise BuildInputError(f"{decision.record_id}: accepted decision lacks reaction_id")
        if decision.reaction_id in by_reaction:
            raise BuildInputError(
                f"Multiple accepted GPRs for {decision.reaction_id}: "
                f"{by_reaction[decision.reaction_id].record_id}, {decision.record_id}"
            )
        try:
            reaction = model.reactions.get_by_id(decision.reaction_id)
        except KeyError as error:
            raise BuildInputError(f"{decision.record_id}: scaffold reaction absent: {decision.reaction_id}") from error
        reaction.gene_reaction_rule = decision.gpr
        reaction.annotation["hx308.gpr_decision_id"] = decision.record_id
        reaction.annotation["hx308.gpr_evidence_grade"] = decision.evidence_grade
        reaction.annotation["hx308.gpr_source"] = decision.source_type
        reaction.annotation["hx308.gpr_evidence_refs"] = decision.evidence_refs
        if decision.traceable_alias_ids:
            reaction.annotation["hx308.traceable_alias"] = list(decision.traceable_alias_ids)
        by_reaction[decision.reaction_id] = decision
    return [{
        "reaction_id": reaction.id,
        "final_gpr": reaction.gene_reaction_rule,
        "decision_id": by_reaction[reaction.id].record_id if reaction.id in by_reaction else "",
        "acceptance_state": "accepted" if reaction.id in by_reaction else "no_accepted_gpr",
        "evidence_grade": by_reaction[reaction.id].evidence_grade if reaction.id in by_reaction else "",
        "decision_source": by_reaction[reaction.id].source_type if reaction.id in by_reaction else "",
    } for reaction in model.reactions]


def _attach_dependencies(model: object, dependencies: list[dict[str, str]]) -> None:
    """Attach dependency provenance without changing any reaction GPR."""
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in dependencies:
        if not row["reaction_id"]:
            raise BuildInputError(f"Dependency {row['dependency_id']} lacks reaction_id")
        try:
            model.reactions.get_by_id(row["reaction_id"])
        except KeyError as error:
            raise BuildInputError(
                f"Dependency {row['dependency_id']} references absent reaction {row['reaction_id']}"
            ) from error
        grouped.setdefault(row["reaction_id"], []).append(row)
    for reaction_id, rows in grouped.items():
        reaction = model.reactions.get_by_id(reaction_id)
        reaction.annotation["hx308.enzyme_dependency_id"] = [row["dependency_id"] for row in rows]
        reaction.annotation["hx308.enzyme_dependency_gene"] = [row["gene_id"] for row in rows]
        reaction.annotation["hx308.enzyme_dependency_type"] = [row["dependency_type"] for row in rows]


def _mark_provisional_biomass(model: object, biomass_reaction_id: str, scaffold_id: str) -> None:
    try:
        biomass = model.reactions.get_by_id(biomass_reaction_id)
    except KeyError as error:
        raise BuildInputError(f"Provisional biomass reaction absent: {biomass_reaction_id}") from error
    biomass.annotation["hx308.biomass_status"] = "provisional_reference_transferred_not_hx308_measured"
    biomass.annotation["hx308.biomass_source_model"] = scaffold_id
    biomass.annotation["hx308.biomass_acceptance"] = "temporary_for_draft_connectivity_only"
    model.objective = biomass


def apply_medium(
    model: object,
    media_path: Path,
    selected_medium: str | None,
) -> dict[str, object]:
    rows = read_tsv(media_path, MEDIA_FIELDS)
    close_all_uptake(model)
    if not selected_medium:
        return {
            "selected_medium": None,
            "status": "all_nutrient_uptake_closed",
            "applied_exchange_count": 0,
        }
    selected = [row for row in rows if row["medium_id"] == selected_medium]
    if not selected:
        raise BuildInputError(f"No media mapping rows for {selected_medium}")
    not_ready = [row for row in selected if row["mapping_status"] != "ready"]
    if not_ready:
        raise BuildInputError(
            f"Medium {selected_medium} is not fully mapped; non-ready rows={len(not_ready)}"
        )
    for row in selected:
        try:
            reaction = model.reactions.get_by_id(row["exchange_reaction_id"])
        except KeyError as error:
            raise BuildInputError(
                f"Medium {selected_medium}: exchange absent {row['exchange_reaction_id']}"
            ) from error
        reaction.bounds = (float(row["lower_bound"]), float(row["upper_bound"]))
    return {
        "selected_medium": selected_medium,
        "status": "fully_mapped_conservative_interface",
        "applied_exchange_count": len(selected),
    }


def _write_tsv(rows: list[dict[str, str]], path: Path, fields: Iterable[str] | None = None) -> None:
    fields = list(fields or (list(rows[0]) if rows else []))
    if not fields:
        raise BuildInputError(f"Cannot infer output fields for {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _manifest(paths: list[Path], root: Path, output: Path) -> None:
    rows = [{
        "artifact": path.name,
        "path": path.relative_to(root).as_posix(),
        "bytes": str(path.stat().st_size),
        "sha256": sha256_file(path),
    } for path in paths]
    _write_tsv(rows, output)


def build_stage1_model(
    *,
    scaffold_path: Path,
    protein_fasta: Path,
    decisions_path: Path,
    lipid_overrides_path: Path,
    dependencies_path: Path,
    aliases_path: Path,
    media_path: Path,
    output_directory: Path,
    model_id: str,
    scaffold_id: str = "iVS1191",
    biomass_reaction_id: str = "biomass",
    selected_medium: str | None = None,
    expected_gene_count: int | None = 9326,
    annotation_evidence: AnnotationEvidencePaths | None = None,
) -> dict[str, object]:
    """Build to a temporary directory and publish outputs only after strict QA passes."""
    import cobra

    if not SBML_SID.fullmatch(model_id):
        raise BuildInputError(
            f"model_id must be a valid SBML SId (letters/digits/underscore; no hyphens): {model_id!r}"
        )
    frozen_gene_ids = read_frozen_gene_ids(protein_fasta)
    if expected_gene_count is not None and len(frozen_gene_ids) != expected_gene_count:
        raise BuildInputError(
            f"Frozen gene-set count mismatch: expected {expected_gene_count}, observed {len(frozen_gene_ids)}"
        )
    aliases = read_aliases(aliases_path, frozen_gene_ids)
    accepted, unresolved = collect_decisions(
        decisions_path, lipid_overrides_path, aliases, frozen_gene_ids
    )
    accepted_dependencies, dependency_unresolved = validate_dependencies(
        dependencies_path, frozen_gene_ids
    )
    unresolved.extend(dependency_unresolved)
    if not accepted:
        raise BuildInputError("Zero accepted GPR decisions: refusing to emit a model artifact")
    output_directory = output_directory.resolve()
    output_directory.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hx308-stage1-build-", dir=output_directory.parent) as directory:
        staging = Path(directory)
        model = cobra.io.read_sbml_model(str(scaffold_path))
        original_structure = scaffold_structure(model)
        template_removal = clear_template_gprs(model)
        model.id = model_id
        model.name = (
            f"HX-308 high-confidence scaffold-mapped core draft "
            f"({scaffold_id} chemistry scaffold)"
        )
        model.annotation["hx308.build_status"] = (
            "high_confidence_scaffold_mapped_core_draft_not_complete_stage1"
        )
        model.annotation["hx308.build_scope"] = (
            "core_GPR_subset_only_full_proteome_candidate_ledgers_remain"
        )
        model.annotation["hx308.chemistry_scaffold"] = scaffold_id
        model.annotation["hx308.scaffold_sha256"] = sha256_file(scaffold_path)
        model.annotation["hx308.gene_set_sha256"] = sha256_file(protein_fasta)
        coverage = _apply_decisions(model, accepted)
        _attach_dependencies(model, accepted_dependencies)
        accepted_gene_ids = {gene.id for gene in model.genes}
        if not accepted_gene_ids <= frozen_gene_ids:
            raise BuildInputError("Internal error: non-frozen genes entered constructed model")
        _mark_provisional_biomass(model, biomass_reaction_id, scaffold_id)
        pre_medium_structure = scaffold_structure(model)
        if pre_medium_structure != original_structure:
            raise BuildInputError(
                "Scaffold chemistry/IDs changed while replacing GPRs; refusing model output"
            )
        medium = apply_medium(model, media_path, selected_medium)
        annotation_result = None
        annotation_artifacts: list[Path] = []
        if annotation_evidence is not None:
            try:
                annotation_result = enrich_stage1_annotations(model, annotation_evidence)
            except (FileNotFoundError, KeyError, ValueError) as error:
                raise BuildInputError(
                    f"Annotation enrichment failed: {type(error).__name__}: {error}"
                ) from error
            model.annotation["hx308.annotation_enrichment"] = (
                "evidence_conservative_stage1_v1"
            )
            model.annotation["hx308.homolog_identity_policy"] = (
                "homolog_accessions_are_evidence_not_HX_accessions"
            )
            annotation_artifacts = write_annotation_enrichment_report(
                annotation_result, staging
            )

        xml_path = staging / f"{model_id}.xml"
        cobra.io.write_sbml_model(model, str(xml_path))
        qa = audit_sbml_fbc_roundtrip(xml_path)
        if qa["status"] != "PASS":
            raise BuildInputError(f"Constructed model failed structural QA: {qa['checks']}")
        # Record the durable publication path, not the temporary staging path
        # that is deleted after the atomic output-directory move.
        qa["model_path"] = (output_directory / xml_path.name).as_posix()
        qa_path = staging / "sbml_roundtrip.json"
        write_json(qa, qa_path)
        coverage_path = staging / "gpr_coverage.tsv"
        _write_tsv(coverage, coverage_path)
        unresolved_path = staging / "unresolved_ledger.tsv"
        _write_tsv(
            unresolved,
            unresolved_path,
            ("record_type", "record_id", "reaction_id", "acceptance_state", "evidence_grade", "proposed_gpr", "reason"),
        )
        dependencies_out = staging / "enzyme_dependencies.tsv"
        _write_tsv(accepted_dependencies, dependencies_out, DEPENDENCY_FIELDS)
        aliases_out = staging / "gene_aliases.tsv"
        _write_tsv(list(aliases.values()), aliases_out, ALIAS_FIELDS)
        card = {
            "model_id": model_id,
            "status": "high_confidence_scaffold_mapped_core_draft_not_complete_stage1",
            "scope_statement": (
                "This model contains only the high-confidence scaffold-mapped GPR "
                "core. It is not the complete Stage 1 reconstruction; full-proteome "
                "metabolic candidates remain outside the current GPR set."
            ),
            "model_sha256": sha256_file(xml_path),
            "chemistry_and_compartment_scaffold": {
                "model_id": scaffold_id,
                "path": scaffold_path.as_posix(),
                "sha256": sha256_file(scaffold_path),
                "usage": "reaction/metabolite/compartment scaffold only; every template GPR removed",
                "structure_before_medium": original_structure,
                **template_removal,
            },
            "frozen_gene_set": {
                "path": protein_fasta.as_posix(), "sha256": sha256_file(protein_fasta),
                "gene_count": len(frozen_gene_ids), "accepted_model_gene_count": len(accepted_gene_ids),
            },
            "accepted_gpr_decision_count": len(accepted),
            "accepted_gpr_reaction_count": sum(row["acceptance_state"] == "accepted" for row in coverage),
            "unresolved_record_count": len(unresolved),
            "accepted_enzyme_dependency_count": len(accepted_dependencies),
            "provisional_biomass": {
                "reaction_id": biomass_reaction_id,
                "source_model": scaffold_id,
                "status": "not_HX308_measured; temporary draft connectivity objective",
            },
            "medium": medium,
            "annotation_enrichment": (
                {
                    "status": "applied",
                    "counts": annotation_result["counts"],
                    "policy": annotation_result["policy"],
                }
                if annotation_result is not None
                else {"status": "not_requested"}
            ),
            "structural_qa": qa["status"],
            "release_statement": (
                "This high-confidence core draft is neither a complete Stage 1 "
                "reconstruction nor release-accepted merely because SBML, MEMOTE, "
                "or metabolic-task checks run."
            ),
        }
        card_path = staging / "model_card.json"
        write_json(card, card_path)
        source_manifest = {
            "scaffold": sha256_file(scaffold_path), "protein_fasta": sha256_file(protein_fasta),
            "accepted_decisions": sha256_file(decisions_path), "lipid_overrides": sha256_file(lipid_overrides_path),
            "dependencies": sha256_file(dependencies_path), "aliases": sha256_file(aliases_path),
            "media_mapping": sha256_file(media_path),
        }
        if annotation_evidence is not None:
            source_manifest["annotation_evidence"] = {
                name: {"path": path.as_posix(), "sha256": sha256_file(path)}
                for name, path in annotation_evidence.as_dict().items()
            }
        build_provenance_path = staging / "build_provenance.json"
        write_json({
            "inputs": source_manifest,
            "builder": "src/gsmm/model_build/stage1.py",
            "cobra_version": cobra.__version__,
            "selected_medium": selected_medium,
        }, build_provenance_path)
        artifacts = [
            xml_path, qa_path, coverage_path, unresolved_path, dependencies_out,
            aliases_out, card_path, build_provenance_path,
            *annotation_artifacts,
        ]
        manifest_path = staging / "build_manifest.tsv"
        _manifest(artifacts, staging, manifest_path)
        if output_directory.exists():
            raise BuildInputError(f"Output directory already exists; refusing overwrite: {output_directory}")
        shutil.move(staging.as_posix(), output_directory.as_posix())
    return card
