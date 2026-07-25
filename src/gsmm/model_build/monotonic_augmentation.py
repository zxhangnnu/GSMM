"""Build a curated-core-preserving iHX308 monotonic augmentation."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

from cobra import Metabolite, Reaction
from cobra.io import read_sbml_model, write_sbml_model
from cobra.util.solver import linear_reaction_coefficients


EXPECTED_CORE_SHA256 = (
    "297c4087c04b80773d36bef81b190a4dee85e0ddcd5ceb1606fe7925331d6233"
)
EXPECTED_REFERENCE_SHA256 = (
    "e143f075a6e85b2a1ae84e335e3a58eca3b9af94ecd6b46bab43ab8d8412c097"
)
EXPECTED_CORE_COUNTS = {"reactions": 3015, "metabolites": 2576, "genes": 1648}

METABOLITE_ANNOTATION_KEYS = (
    "bigg.metabolite",
    "biocyc",
    "chebi",
    "hmdb",
    "inchi",
    "inchikey",
    "kegg.compound",
    "metanetx.chemical",
    "pubchem.compound",
    "reactome",
    "seed.compound",
)
METABOLITE_IDENTITY_KEYS = (
    "inchikey",
    "kegg.compound",
    "metanetx.chemical",
    "chebi",
    "seed.compound",
    "bigg.metabolite",
)
ADMITTED_REACTION_ID = "HX308_R00835_c"
DEFERRED_REACTION_IDS = ("HX308_R03947_c", "HX308_R02335_c")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _counts(model: Any) -> dict[str, int]:
    return {
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
    }


def _as_values(value: Any) -> list[str]:
    if value is None:
        return []
    values = value if isinstance(value, list) else [value]
    return [str(item) for item in values if str(item)]


def _safe_reference_values(entity: Any, key: str) -> set[str]:
    values = set(_as_values(entity.annotation.get(key)))
    # Several historical reference annotations serialize multiple identifiers
    # as one semicolon-delimited token. Do not propagate those invalid tokens.
    if key != "inchi":
        values = {value for value in values if ";" not in value}
    return values


def _merge_annotation(entity: Any, key: str, additions: Iterable[str]) -> list[str]:
    before = set(_as_values(entity.annotation.get(key)))
    new_values = sorted(set(additions) - before)
    if not new_values:
        return []
    merged = sorted(before | set(new_values))
    entity.annotation[key] = merged[0] if len(merged) == 1 else merged
    return new_values


def _propagate_unique_exact_xrefs(
    model: Any,
    reference: Any,
) -> list[dict[str, str]]:
    """Propagate only unique formula/charge- and compartment-compatible xrefs."""

    index: dict[tuple[str, str, str], set[Any]] = defaultdict(set)
    for metabolite in reference.metabolites:
        for key in METABOLITE_IDENTITY_KEYS:
            for value in _safe_reference_values(metabolite, key):
                index[(metabolite.compartment, key, value)].add(metabolite)

    ledger: list[dict[str, str]] = []
    for metabolite in model.metabolites:
        matches: set[Any] = set()
        for key in METABOLITE_IDENTITY_KEYS:
            for value in _safe_reference_values(metabolite, key):
                matches.update(index[(metabolite.compartment, key, value)])
        matches = {
            candidate
            for candidate in matches
            if candidate.formula == metabolite.formula
            and candidate.charge == metabolite.charge
        }
        if len(matches) != 1:
            continue
        reference_metabolite = next(iter(matches))
        for key in METABOLITE_ANNOTATION_KEYS:
            additions = _merge_annotation(
                metabolite,
                key,
                _safe_reference_values(reference_metabolite, key),
            )
            for accession in additions:
                ledger.append(
                    {
                        "entity_type": "metabolite",
                        "entity_id": metabolite.id,
                        "annotation_namespace": key,
                        "accession": accession,
                        "reference_entity_id": reference_metabolite.id,
                        "admission_basis": (
                            "unique_shared_public_identifier+same_compartment"
                            "+same_formula+same_charge"
                        ),
                    }
                )

    # Reaction identifiers alone do not establish topology- and
    # compartment-specific identity. In particular, exchange, transport, and
    # internal reactions may share a database accession while representing
    # different model operations. No reaction xref is propagated here; new
    # reactions receive only their directly reviewed canonical annotations.
    return ledger


def _add_admitted_g6pd(model: Any) -> None:
    reaction = Reaction(ADMITTED_REACTION_ID)
    reaction.name = "D-glucose-6-phosphate dehydrogenase (NADP+)"
    reaction.lower_bound = 0.0
    reaction.upper_bound = 1000.0
    reaction.add_metabolites(
        {
            model.metabolites.get_by_id("ms_cpd00079[c]"): -1.0,
            model.metabolites.get_by_id("nadp[c]"): -1.0,
            model.metabolites.get_by_id("d6pgl[c]"): 1.0,
            model.metabolites.get_by_id("h[c]"): 1.0,
            model.metabolites.get_by_id("nadph[c]"): 1.0,
        }
    )
    reaction.gene_reaction_rule = "A6492"
    reaction.annotation = {
        "sbo": "SBO:0000176",
        "bigg.reaction": "G6PDH2r",
        "brenda": "1.1.1.49",
        "ec-code": "1.1.1.49",
        "kegg.reaction": "R00835",
        "metanetx.reaction": "MNXR99907",
        "rhea": "15841",
        "seed.reaction": ["rxn00604", "rxn15072", "rxn30383", "rxn34218", "rxn35355"],
        "hx308.candidate_reaction_id": "CR_3112384C83EC652FD8E0",
        "hx308.admission_status": "manual_review_admitted",
        "hx308.gpr_review": "A6492_only;A5580_rejected_as_hexokinase",
        "hx308.localization_review": "A6492_cytosol_supported",
        "hx308.threshold_validation_status": "rule_based_unvalidated_manual_review",
        "hx308.score_calibration_status": "not_probabilistic",
    }
    model.add_reactions([reaction])


def _add_deferred_review_reactions(model: Any) -> None:
    siro = Reaction("HX308_R03947_c")
    siro.name = "Precorrin-2 dehydrogenase candidate"
    siro.bounds = (0.0, 0.0)
    siro.add_metabolites(
        {
            model.metabolites.get_by_id("nad[c]"): -1.0,
            model.metabolites.get_by_id("precor[c]"): -1.0,
            model.metabolites.get_by_id("ms_cpd03426[c]"): 1.0,
            model.metabolites.get_by_id("h[c]"): 2.0,
            model.metabolites.get_by_id("nadh[c]"): 1.0,
        }
    )
    siro.gene_reaction_rule = "A2664"
    siro.annotation = {
        "sbo": "SBO:0000176",
        "bigg.reaction": "SHCHD2",
        "ec-code": "1.3.1.76",
        "kegg.reaction": "R03947",
        "metanetx.reaction": "MNXR104373",
        "rhea": "15613",
        "seed.reaction": "rxn02774",
        "hx308.candidate_reaction_id": "CR_F24B98819F231DC85C46",
        "hx308.admission_status": "deferred_zero_bound",
        "hx308.defer_reason": "gene_function_and_localization_conflict_requires_review",
    }
    model.add_reactions([siro])

    chitin = Metabolite(
        "HX308_chitin_candidate[c]",
        name="chitin candidate pool",
        formula="C8H13NO5",
        charge=0,
        compartment="c",
    )
    chitin.annotation = {
        "sbo": "SBO:0000247",
        "kegg.compound": "C00461",
        "metanetx.chemical": "MNXM1271",
        "seed.compound": "cpd22519",
        "hx308.admission_status": "deferred_candidate_metabolite",
    }
    synthase = Reaction("HX308_R02335_c")
    synthase.name = "Chitin synthase candidate"
    synthase.bounds = (0.0, 0.0)
    synthase.add_metabolites(
        {
            model.metabolites.get_by_id("udpnag[c]"): -1.0,
            chitin: 1.0,
            model.metabolites.get_by_id("h[c]"): 1.0,
            model.metabolites.get_by_id("udp[c]"): 1.0,
        }
    )
    synthase.gene_reaction_rule = "A8510"
    synthase.annotation = {
        "sbo": "SBO:0000176",
        "ec-code": "2.4.1.16",
        "kegg.reaction": "R02335",
        "rhea": "16637",
        "seed.reaction": "rxn06153",
        "hx308.candidate_reaction_id": "CR_ED30616599A8E205DBB7",
        "hx308.admission_status": "deferred_zero_bound",
        "hx308.defer_reason": "chitin_synthase_domain_but_gene_model_lacks_expected_tm_topology",
    }
    model.add_reactions([synthase])
    gene = model.genes.get_by_id("A8510")
    gene.annotation = {
        "sbo": "SBO:0000243",
        "kegg.orthology": ["K00698", "K10356"],
        "hx308.functional_evidence": "eggNOG_EC_2.4.1.16+Chitin_synth_2+Myosin_head",
        "hx308.review_status": "deferred_gene_model_topology_review",
    }


def _objective(model: Any) -> dict[str, float]:
    return {
        reaction.id: float(coefficient)
        for reaction, coefficient in linear_reaction_coefficients(model).items()
    }


def _core_state(model: Any) -> dict[str, tuple[dict[str, float], float, float, str]]:
    return {
        reaction.id: (
            {
                metabolite.id: float(coefficient)
                for metabolite, coefficient in reaction.metabolites.items()
            },
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            reaction.gene_reaction_rule,
        )
        for reaction in model.reactions
    }


def _write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"Refusing to write empty ledger: {path}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=tuple(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def build_monotonic_augmentation(
    core_model_path: Path,
    reference_model_path: Path,
    output_directory: Path,
) -> dict[str, Any]:
    """Build v0.3new without deleting or replacing curated-core entities."""

    core_model_path = core_model_path.resolve()
    reference_model_path = reference_model_path.resolve()
    output_directory = output_directory.resolve()
    if sha256_file(core_model_path) != EXPECTED_CORE_SHA256:
        raise ValueError("Core model SHA-256 does not match the frozen balanced v0.2")
    if sha256_file(reference_model_path) != EXPECTED_REFERENCE_SHA256:
        raise ValueError("Reference model SHA-256 does not match the reviewed F00 snapshot")

    core = read_sbml_model(str(core_model_path))
    reference = read_sbml_model(str(reference_model_path))
    if _counts(core) != EXPECTED_CORE_COUNTS:
        raise ValueError(f"Unexpected core counts: {_counts(core)}")
    frozen_state = _core_state(core)
    frozen_objective = _objective(core)
    before_flux = float(core.slim_optimize())

    simulation = core.copy()
    xref_ledger = _propagate_unique_exact_xrefs(simulation, reference)
    _add_admitted_g6pd(simulation)
    simulation.id = "iHX308_GEM_v0_3new_monotonic"
    simulation.name = "iHX308 GEM v0.3new monotonic evidence augmentation"

    if _objective(simulation) != frozen_objective:
        raise AssertionError("Objective definition changed")
    for reaction_id, state in frozen_state.items():
        reaction = simulation.reactions.get_by_id(reaction_id)
        current = (
            {
                metabolite.id: float(coefficient)
                for metabolite, coefficient in reaction.metabolites.items()
            },
            float(reaction.lower_bound),
            float(reaction.upper_bound),
            reaction.gene_reaction_rule,
        )
        if current != state:
            raise AssertionError(f"Curated-core executable state changed: {reaction_id}")
    admitted = simulation.reactions.get_by_id(ADMITTED_REACTION_ID)
    if admitted.check_mass_balance():
        raise AssertionError(f"{ADMITTED_REACTION_ID} is not mass/charge balanced")
    after_flux = float(simulation.slim_optimize())
    if after_flux + 1e-12 < before_flux:
        raise AssertionError("Default objective decreased after augmentation")

    evidence = simulation.copy()
    _add_deferred_review_reactions(evidence)
    evidence.id = "iHX308_GENRE_v0_3new_evidence_review"
    evidence.name = "iHX308 v0.3new evidence-retaining review model"
    for reaction_id in DEFERRED_REACTION_IDS:
        if evidence.reactions.get_by_id(reaction_id).bounds != (0.0, 0.0):
            raise AssertionError(f"Deferred candidate is executable: {reaction_id}")
        if evidence.reactions.get_by_id(reaction_id).check_mass_balance():
            raise AssertionError(f"Deferred candidate is unbalanced: {reaction_id}")

    output_directory.mkdir(parents=True, exist_ok=True)
    simulation_path = output_directory / "iHX308-GEM-v0.3new-simulation-qualified.xml"
    evidence_path = output_directory / "iHX308-GENRE-v0.3new-evidence-review.xml"
    write_sbml_model(simulation, str(simulation_path))
    write_sbml_model(evidence, str(evidence_path))

    roundtrip = read_sbml_model(str(simulation_path))
    if _counts(roundtrip) != _counts(simulation):
        raise AssertionError("Simulation model counts changed after SBML round-trip")
    if roundtrip.reactions.get_by_id(ADMITTED_REACTION_ID).check_mass_balance():
        raise AssertionError("Admitted reaction failed SBML round-trip balance")

    decisions = [
        {
            "candidate_reaction_id": "CR_3112384C83EC652FD8E0",
            "model_reaction_id": ADMITTED_REACTION_ID,
            "canonical_reaction": "RHEA:15841",
            "decision": "admitted_simulation_qualified",
            "gpr": "A6492",
            "manual_review": (
                "A6492 K00036 cross-source support; cytosol agreement; "
                "A5580 removed because orthology supports hexokinase K00844"
            ),
            "network_role": "connects generic D-glucose-6-phosphate draft branch to PPP",
        },
        {
            "candidate_reaction_id": "CR_F24B98819F231DC85C46",
            "model_reaction_id": "HX308_R03947_c",
            "canonical_reaction": "RHEA:15613",
            "decision": "deferred_evidence_only_zero_bound",
            "gpr": "A2664",
            "manual_review": "K02302 is eggNOG-only and localization conflicts with cytosol",
            "network_role": "possible siroheme pathway completion",
        },
        {
            "candidate_reaction_id": "CR_ED30616599A8E205DBB7",
            "model_reaction_id": "HX308_R02335_c",
            "canonical_reaction": "RHEA:16637",
            "decision": "deferred_evidence_only_zero_bound",
            "gpr": "A8510",
            "manual_review": (
                "EC/domain evidence supports chitin synthase, but the 945-aa "
                "gene model lacks expected transmembrane topology"
            ),
            "network_role": "possible chitin/cell-wall synthesis",
        },
    ]
    _write_tsv(output_directory / "candidate_decision_ledger.tsv", decisions)
    _write_tsv(output_directory / "xref_addition_ledger.tsv", xref_ledger)

    manifest = {
        "status": "BUILT_V03NEW_MONOTONIC_AUGMENTATION",
        "version": "v0.3new",
        "method_name": "monotonic_evidence_constrained_augmentation",
        "method_status": "working_method_name_not_novelty_claim",
        "source_core": {
            "path": core_model_path.as_posix(),
            "sha256": EXPECTED_CORE_SHA256,
            "counts": EXPECTED_CORE_COUNTS,
            "default_objective_flux": before_flux,
        },
        "reference_snapshot": {
            "path": reference_model_path.as_posix(),
            "sha256": EXPECTED_REFERENCE_SHA256,
        },
        "simulation_qualified": {
            "path": simulation_path.as_posix(),
            "sha256": sha256_file(simulation_path),
            "counts": _counts(roundtrip),
            "default_objective_flux": float(roundtrip.slim_optimize()),
            "admitted_reactions": [ADMITTED_REACTION_ID],
        },
        "evidence_review": {
            "path": evidence_path.as_posix(),
            "sha256": sha256_file(evidence_path),
            "counts": _counts(read_sbml_model(str(evidence_path))),
            "deferred_zero_bound_reactions": list(DEFERRED_REACTION_IDS),
        },
        "monotonicity": {
            "core_reactions_deleted": [],
            "core_metabolites_deleted": [],
            "core_genes_deleted": [],
            "swap_constraints_added": False,
            "core_stoichiometry_bounds_gprs_preserved": True,
            "objective_preserved": True,
        },
        "annotation_additions": {
            "ledger_rows": len(xref_ledger),
            "entities": len(
                {(row["entity_type"], row["entity_id"]) for row in xref_ledger}
            ),
        },
        "formula_interpretation": (
            "The former scalar formula is retained only as an addition-ranking "
            "aid. Hard gates and manual biochemical review determine admission; "
            "the frozen curated core is outside the deletion search space."
        ),
    }
    (output_directory / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return manifest
