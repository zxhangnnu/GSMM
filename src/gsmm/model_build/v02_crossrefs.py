"""Traceable public cross-reference enrichment for the iHX308 v0.2 release.

This module only propagates identifiers through frozen, explicit identity
links.  It never treats an HX308 homolog as an accession assigned to HX308,
and it never changes chemistry, bounds, GPRs, or layer membership.
"""

from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from gsmm.model_build.annotations import classify_sbo


CHEMICAL_PREFIXES = {
    "bigg.metabolite": "bigg.metabolite",
    "biocyc": "metacyc.compound",
    "chebi": "chebi",
    "hmdb": "hmdb",
    "kegg.compound": "kegg.compound",
    "reactome": "reactome",
    "seed.compound": "seed.compound",
}
REACTION_PREFIXES = {
    "bigg.reaction": "bigg.reaction",
    "biocyc": "metacyc.reaction",
    "kegg.reaction": "kegg.reaction",
    "rhea": "rhea",
    "seed.reaction": "seed.reaction",
}
REACTOME_PATTERN = re.compile(r"R-[A-Z]{3}-\d+(?:-\d+)?|REACT_\d+(?:\.\d+)?")
EC_PATTERN = re.compile(
    r"(?:\d+\.-\.-\.-|\d+\.\d+\.-\.-|"
    r"\d+\.\d+\.\d+\.-|\d+\.\d+\.\d+\.(?:n)?\d+)"
)

LEDGER_FIELDS = (
    "component_type",
    "component_id",
    "namespace",
    "added_identifiers",
    "mapping_basis",
    "source_path",
    "source_version",
)


@dataclass(frozen=True)
class V02CrossrefSources:
    """Frozen public mapping inputs for the post-PBOX annotation pass."""

    ec_annotation_source: Path
    mnx_chem_xref: Path
    mnx_reac_xref: Path
    rhea_xrefs: Path
    pubchem_inchikey_cids: Path


def _values(value: object) -> set[str]:
    if value is None:
        return set()
    if isinstance(value, (list, tuple, set)):
        return {str(item).strip() for item in value if str(item).strip()}
    text = str(value).strip()
    return {text} if text else set()


def _relative(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def _read_mnx_xrefs(
    path: Path,
    prefixes: Iterable[str],
) -> dict[str, dict[str, set[str]]]:
    """Index primary MNXref source identifiers by canonical MNX identifier."""
    output = {prefix: defaultdict(set) for prefix in prefixes}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or "\t" not in line:
                continue
            source, mnx_id, *remaining = line.rstrip("\n").split("\t")
            prefix, separator, identifier = source.partition(":")
            if not separator or prefix not in output:
                continue
            description = remaining[0] if remaining else ""
            if "secondary/obsolete/fantasy identifier" in description.lower():
                continue
            output[prefix][mnx_id].add(identifier)
    return output


def _read_pubchem_mapping(path: Path) -> dict[str, set[str]]:
    output: dict[str, set[str]] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            inchikey = row["inchikey"].strip()
            cids = {
                item for item in row["pubchem_cids"].split(";")
                if item and item.isdigit()
            }
            if inchikey and cids:
                output[inchikey] = cids
    return output


def _read_rhea_reactome(path: Path) -> dict[str, set[str]]:
    output: dict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["DB"] != "REACTOME":
                continue
            # Rhea includes a Reactome revision suffix (for example '.5').
            # identifiers.org and MEMOTE use the stable identifier without it.
            stable_id = row["ID"].split(".", 1)[0]
            if not REACTOME_PATTERN.fullmatch(stable_id):
                continue
            output[row["RHEA_ID"]].add(stable_id)
            output[row["MASTER_ID"]].add(stable_id)
    return output


def _normalize(namespace: str, identifiers: Iterable[str]) -> set[str]:
    values = {str(item).strip() for item in identifiers if str(item).strip()}
    if namespace == "chebi":
        values = {
            value if value.startswith("CHEBI:") else f"CHEBI:{value}"
            for value in values
        }
    elif namespace == "hmdb":
        values = {value for value in values if re.fullmatch(r"HMDB\d{5}", value)}
    elif namespace == "reactome":
        values = {value for value in values if REACTOME_PATTERN.fullmatch(value)}
    elif namespace == "rhea":
        values = {value for value in values if re.fullmatch(r"\d{5}", value)}
    elif namespace == "pubchem.compound":
        values = {value for value in values if value.isdigit()}
    elif namespace == "brenda":
        values = {value for value in values if EC_PATTERN.fullmatch(value)}
    return values


def _merge_annotation(
    component: Any,
    namespace: str,
    identifiers: Iterable[str],
) -> set[str]:
    additions = _normalize(namespace, identifiers) - _values(
        component.annotation.get(namespace)
    )
    if not additions:
        return set()
    merged = sorted(_values(component.annotation.get(namespace)) | additions)
    component.annotation[namespace] = merged[0] if len(merged) == 1 else merged
    return additions


def _ledger_row(
    component_type: str,
    component_id: str,
    namespace: str,
    additions: Iterable[str],
    mapping_basis: str,
    source_path: str,
    source_version: str,
) -> dict[str, str]:
    return {
        "component_type": component_type,
        "component_id": component_id,
        "namespace": namespace,
        "added_identifiers": ";".join(sorted(additions)),
        "mapping_basis": mapping_basis,
        "source_path": source_path,
        "source_version": source_version,
    }


def enrich_v02_crossreferences(
    model: Any,
    sources: V02CrossrefSources,
    *,
    root: Path,
) -> dict[str, object]:
    """Enrich exact public xrefs and return an auditable change ledger."""
    before_counts = {
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
    }
    reaction_state = {
        reaction.id: (reaction.reaction, reaction.bounds, str(reaction.gpr))
        for reaction in model.reactions
    }
    previous_sbo = {
        ("metabolite", metabolite.id): _values(metabolite.annotation.get("sbo"))
        for metabolite in model.metabolites
    }
    previous_sbo.update({
        ("reaction", reaction.id): _values(reaction.annotation.get("sbo"))
        for reaction in model.reactions
    })

    chem_indexes = _read_mnx_xrefs(
        sources.mnx_chem_xref, CHEMICAL_PREFIXES.values()
    )
    reaction_indexes = _read_mnx_xrefs(
        sources.mnx_reac_xref, REACTION_PREFIXES.values()
    )
    pubchem = _read_pubchem_mapping(sources.pubchem_inchikey_cids)
    rhea_reactome = _read_rhea_reactome(sources.rhea_xrefs)
    ledger: list[dict[str, str]] = []

    mnx_chem_source = _relative(sources.mnx_chem_xref, root)
    mnx_reac_source = _relative(sources.mnx_reac_xref, root)
    ec_annotation_source = _relative(sources.ec_annotation_source, root)
    pubchem_source = _relative(sources.pubchem_inchikey_cids, root)
    rhea_source = _relative(sources.rhea_xrefs, root)

    for metabolite in model.metabolites:
        mnx_ids = _values(metabolite.annotation.get("metanetx.chemical"))
        for namespace, prefix in CHEMICAL_PREFIXES.items():
            candidates = {
                identifier
                for mnx_id in mnx_ids
                for identifier in chem_indexes[prefix].get(mnx_id, set())
            }
            additions = _merge_annotation(metabolite, namespace, candidates)
            if additions:
                ledger.append(_ledger_row(
                    "metabolite", metabolite.id, namespace, additions,
                    "exact_metanetx_chemical_identity", mnx_chem_source,
                    "MetaNetX/MNXref 4.5",
                ))
        pubchem_ids = {
            cid
            for inchikey in _values(metabolite.annotation.get("inchikey"))
            for cid in pubchem.get(inchikey, set())
        }
        additions = _merge_annotation(
            metabolite, "pubchem.compound", pubchem_ids
        )
        if additions:
            ledger.append(_ledger_row(
                "metabolite", metabolite.id, "pubchem.compound", additions,
                "exact_inchikey_match", pubchem_source,
                "PubChem PUG REST accessed 2026-07-18",
            ))

    for reaction in model.reactions:
        mnx_ids = _values(reaction.annotation.get("metanetx.reaction"))
        for namespace, prefix in REACTION_PREFIXES.items():
            candidates = {
                identifier
                for mnx_id in mnx_ids
                for identifier in reaction_indexes[prefix].get(mnx_id, set())
            }
            additions = _merge_annotation(reaction, namespace, candidates)
            if additions:
                ledger.append(_ledger_row(
                    "reaction", reaction.id, namespace, additions,
                    "exact_metanetx_reaction_identity", mnx_reac_source,
                    "MetaNetX/MNXref 4.5",
                ))
        additions = _merge_annotation(
            reaction, "brenda", _values(reaction.annotation.get("ec-code"))
        )
        if additions:
            ledger.append(_ledger_row(
                "reaction", reaction.id, "brenda", additions,
                "same_enzyme_commission_identifier", ec_annotation_source,
                "inherited reaction EC annotation; BRENDA namespace policy v0.2",
            ))
        reactome_ids = {
            identifier
            for rhea_id in _values(reaction.annotation.get("rhea"))
            for identifier in rhea_reactome.get(rhea_id, set())
        }
        additions = _merge_annotation(reaction, "reactome", reactome_ids)
        if additions:
            ledger.append(_ledger_row(
                "reaction", reaction.id, "reactome", additions,
                "Rhea_to_Reactome_crossreference", rhea_source, "Rhea 141",
            ))

    classify_sbo(model)
    for metabolite in model.metabolites:
        current = _values(metabolite.annotation.get("sbo"))
        additions = current - previous_sbo[("metabolite", metabolite.id)]
        if additions:
            ledger.append(_ledger_row(
                "metabolite", metabolite.id, "sbo", additions,
                "component_type_classification", "src/gsmm/model_build/annotations.py",
                "SBO classification policy v0.2",
            ))
    for reaction in model.reactions:
        current = _values(reaction.annotation.get("sbo"))
        additions = current - previous_sbo[("reaction", reaction.id)]
        if additions:
            ledger.append(_ledger_row(
                "reaction", reaction.id, "sbo", additions,
                "reaction_role_classification", "src/gsmm/model_build/annotations.py",
                "SBO classification policy v0.2",
            ))

    after_counts = {
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
    }
    if before_counts != after_counts:
        raise ValueError("Annotation enrichment changed model entity counts")
    changed_reaction_state = [
        reaction.id for reaction in model.reactions
        if reaction_state[reaction.id]
        != (reaction.reaction, reaction.bounds, str(reaction.gpr))
    ]
    if changed_reaction_state:
        raise ValueError(
            "Annotation enrichment changed chemistry, bounds, or GPRs: "
            + ";".join(changed_reaction_state[:10])
        )

    namespace_counts = Counter(row["namespace"] for row in ledger)
    component_counts = Counter(row["component_type"] for row in ledger)
    return {
        "ledger": sorted(
            ledger,
            key=lambda row: (
                row["component_type"], row["component_id"], row["namespace"]
            ),
        ),
        "summary": {
            "schema_version": "1.0.0",
            "status": "PASS",
            "entity_counts_before": before_counts,
            "entity_counts_after": after_counts,
            "deleted_entity_counts": {
                "reactions": 0,
                "metabolites": 0,
                "genes": 0,
            },
            "chemistry_changes": 0,
            "bound_changes": 0,
            "gpr_changes": 0,
            "ledger_rows": len(ledger),
            "changed_components_by_type": dict(sorted(component_counts.items())),
            "ledger_rows_by_namespace": dict(sorted(namespace_counts.items())),
            "gene_accession_policy": (
                "No homolog accession is asserted as an HX308 UniProt, NCBI, "
                "RefSeq, or KEGG gene accession."
            ),
            "reactome_policy": (
                "Rhea-to-Reactome links are exact reaction cross-references; "
                "they do not assert HX308 pathway membership or expression."
            ),
        },
    }
