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
BIOCYC_PATTERN = re.compile(r"^[A-Z-0-9]+(?<!CHEBI)(\:)?[A-Za-z0-9+_.%-]+$")
EC_PATTERN = re.compile(
    r"(?:\d+\.-\.-\.-|\d+\.\d+\.-\.-|"
    r"\d+\.\d+\.\d+\.-|\d+\.\d+\.\d+\.(?:n)?\d+)"
)

LEDGER_FIELDS = (
    "component_type",
    "component_id",
    "namespace",
    "added_identifiers",
    "removed_identifiers",
    "mapping_basis",
    "source_path",
    "source_version",
)


@dataclass(frozen=True)
class V02CrossrefSources:
    """Frozen public mapping inputs for the post-PBOX annotation pass."""

    ec_annotation_source: Path
    mnx_chem_prop: Path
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


def _reverse_mnx_xrefs(
    indexes: dict[str, dict[str, set[str]]],
) -> dict[str, dict[str, set[str]]]:
    output: dict[str, dict[str, set[str]]] = {}
    for prefix, by_mnx in indexes.items():
        reverse: dict[str, set[str]] = defaultdict(set)
        for mnx_id, identifiers in by_mnx.items():
            if not re.fullmatch(r"MNX[MR]\d+", mnx_id):
                continue
            for identifier in identifiers:
                reverse[identifier].add(mnx_id)
        output[prefix] = reverse
    return output


def _xref_identifier_values(component: Any, namespace: str) -> set[str]:
    values = _values(component.annotation.get(namespace))
    if namespace == "chebi":
        return {value.removeprefix("CHEBI:") for value in values}
    if namespace == "biocyc":
        return {value.removeprefix("META:") for value in values}
    return values


def _resolve_unique_existing_xrefs(
    component: Any,
    namespace_prefixes: dict[str, str],
    reverse_indexes: dict[str, dict[str, set[str]]],
) -> tuple[str, set[str]]:
    candidates: set[str] = set()
    ambiguous = False
    for namespace, prefix in namespace_prefixes.items():
        reverse = reverse_indexes[prefix]
        for identifier in _xref_identifier_values(component, namespace):
            matches = reverse.get(identifier, set())
            if len(matches) > 1:
                ambiguous = True
            candidates.update(matches)
    if ambiguous:
        return "ambiguous_source_xref_not_added", candidates
    if len(candidates) == 1:
        return "exact_unique_mnx_added_from_existing_xref", candidates
    if len(candidates) > 1:
        return "conflicting_source_xrefs_not_added", candidates
    return "no_mnx_xref_match", candidates


def _read_unique_mnx_by_inchikey(
    path: Path,
    wanted_inchikeys: set[str],
) -> tuple[dict[str, str], set[str]]:
    """Return only unambiguous exact InChIKey-to-MNXM identities."""
    candidates: dict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or "\t" not in line:
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            mnx_id, inchikey = fields[0], fields[7]
            if inchikey in wanted_inchikeys and mnx_id.startswith("MNXM"):
                candidates[inchikey].add(mnx_id)
    unique = {
        inchikey: next(iter(mnx_ids))
        for inchikey, mnx_ids in candidates.items()
        if len(mnx_ids) == 1
    }
    ambiguous = {
        inchikey for inchikey, mnx_ids in candidates.items()
        if len(mnx_ids) > 1
    }
    return unique, ambiguous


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
    elif namespace == "kegg.compound":
        values = {value for value in values if re.fullmatch(r"C\d+", value)}
    elif namespace == "kegg.reaction":
        values = {
            match.group(1)
            for value in values
            if (match := re.fullmatch(r"(R\d+)(?:#\d+)?", value))
        }
    elif namespace == "biocyc":
        values = {value for value in values if BIOCYC_PATTERN.fullmatch(value)}
    elif namespace == "metanetx.chemical":
        values = {value for value in values if re.fullmatch(r"MNXM\d+", value)}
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
    *,
    removed: Iterable[str] = (),
) -> dict[str, str]:
    return {
        "component_type": component_type,
        "component_id": component_id,
        "namespace": namespace,
        "added_identifiers": ";".join(sorted(additions)),
        "removed_identifiers": ";".join(sorted(removed)),
        "mapping_basis": mapping_basis,
        "source_path": source_path,
        "source_version": source_version,
    }


def _set_annotation(component: Any, namespace: str, values: Iterable[str]) -> None:
    normalized = sorted({str(value) for value in values if str(value)})
    if not normalized:
        component.annotation.pop(namespace, None)
    else:
        component.annotation[namespace] = (
            normalized[0] if len(normalized) == 1 else normalized
        )


def _replace_preserving_removed(
    component: Any,
    component_type: str,
    namespace: str,
    replacement: set[str],
    preservation_namespace: str,
    mapping_basis: str,
    source_path: str,
) -> list[dict[str, str]]:
    before = _values(component.annotation.get(namespace))
    removed = before - replacement
    added = replacement - before
    if not removed and not added:
        return []
    _set_annotation(component, namespace, replacement)
    preserved = _merge_annotation(component, preservation_namespace, removed)
    if preserved != removed:
        raise ValueError(
            f"Could not preserve normalized annotation values for {component.id}"
        )
    return [
        _ledger_row(
            component_type, component.id, namespace, added,
            mapping_basis, source_path, "annotation normalization policy v0.2",
            removed=removed,
        ),
        _ledger_row(
            component_type, component.id, preservation_namespace, preserved,
            "lossless_preservation_of_normalized_source_value", source_path,
            "annotation normalization policy v0.2",
        ),
    ]


def _normalize_legacy_annotation_formats(
    model: Any,
    source_path: str,
) -> tuple[list[dict[str, str]], Counter[str]]:
    ledger: list[dict[str, str]] = []
    audit: Counter[str] = Counter()
    for reaction in model.reactions:
        ec_before = _values(reaction.annotation.get("ec-code"))
        ec_after: set[str] = set()
        for value in ec_before:
            if value.casefold() == "null":
                continue
            tokens = {
                item for item in re.split(r"[|\s]+", value.strip()) if item
            }
            if (
                ("|" in value or re.search(r"\s{2,}", value))
                and all(EC_PATTERN.fullmatch(item) for item in tokens)
            ):
                ec_after.update(tokens)
            else:
                ec_after.add(value)
        rows = _replace_preserving_removed(
            reaction, "reaction", "ec-code", ec_after,
            "hx308.legacy_ec_code_serialization",
            "split_lossless_pipe_delimited_ec_codes", source_path,
        )
        if rows:
            ledger.extend(rows)
            audit["legacy_ec_fields_normalized"] += 1

        kegg_before = _values(reaction.annotation.get("kegg.reaction"))
        kegg_after = {
            match.group(1) if (match := re.fullmatch(r"(R\d+)#\d+", value)) else value
            for value in kegg_before
        }
        rows = _replace_preserving_removed(
            reaction, "reaction", "kegg.reaction", kegg_after,
            "hx308.legacy_kegg_reaction_variant",
            "preserve_local_variant_suffix_and_emit_valid_kegg_id", source_path,
        )
        if rows:
            ledger.extend(rows)
            audit["local_kegg_reaction_suffixes_normalized"] += 1

    for metabolite in model.metabolites:
        mnx_before = _values(metabolite.annotation.get("metanetx.chemical"))
        noncanonical_mnx = {
            value for value in mnx_before
            if not re.fullmatch(r"MNXM\d+", value)
        }
        if noncanonical_mnx:
            ledger.extend(_replace_preserving_removed(
                metabolite, "metabolite", "metanetx.chemical",
                mnx_before - noncanonical_mnx,
                "hx308.metanetx_special_chemical",
                "move_non_identifiers_org_mnx_special_id", source_path,
            ))
            audit["metanetx_special_id_migrations"] += 1

        kegg_before = _values(metabolite.annotation.get("kegg.compound"))
        glycans = {value for value in kegg_before if re.fullmatch(r"G\d+", value)}
        if glycans:
            ledger.extend(_replace_preserving_removed(
                metabolite, "metabolite", "kegg.compound",
                kegg_before - glycans, "kegg.glycan",
                "move_kegg_glycan_id_to_correct_namespace", source_path,
            ))
            audit["kegg_glycan_namespace_migrations"] += 1

        biocyc_before = _values(metabolite.annotation.get("biocyc"))
        invalid_aliases = {
            value for value in biocyc_before
            if not BIOCYC_PATTERN.fullmatch(value)
            and any(
                candidate.split(":", 1)[-1].casefold() == value.casefold()
                and BIOCYC_PATTERN.fullmatch(candidate)
                for candidate in biocyc_before
            )
        }
        if invalid_aliases:
            ledger.extend(_replace_preserving_removed(
                metabolite, "metabolite", "biocyc",
                biocyc_before - invalid_aliases, "hx308.legacy_biocyc_alias",
                "preserve_invalid_case_alias_with_valid_biocyc_companion",
                source_path,
            ))
            audit["biocyc_case_alias_migrations"] += 1
    return ledger, audit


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

    model_inchikeys = {
        inchikey
        for metabolite in model.metabolites
        for inchikey in _values(metabolite.annotation.get("inchikey"))
    }
    mnx_by_inchikey, ambiguous_mnx_inchikeys = _read_unique_mnx_by_inchikey(
        sources.mnx_chem_prop, model_inchikeys
    )
    chem_indexes = _read_mnx_xrefs(
        sources.mnx_chem_xref, CHEMICAL_PREFIXES.values()
    )
    reverse_chem_indexes = _reverse_mnx_xrefs(chem_indexes)
    reaction_indexes = _read_mnx_xrefs(
        sources.mnx_reac_xref, REACTION_PREFIXES.values()
    )
    reverse_reaction_indexes = _reverse_mnx_xrefs(reaction_indexes)
    pubchem = _read_pubchem_mapping(sources.pubchem_inchikey_cids)
    rhea_reactome = _read_rhea_reactome(sources.rhea_xrefs)
    ledger: list[dict[str, str]] = []

    mnx_chem_prop_source = _relative(sources.mnx_chem_prop, root)
    mnx_chem_source = _relative(sources.mnx_chem_xref, root)
    mnx_reac_source = _relative(sources.mnx_reac_xref, root)
    ec_annotation_source = _relative(sources.ec_annotation_source, root)
    pubchem_source = _relative(sources.pubchem_inchikey_cids, root)
    rhea_source = _relative(sources.rhea_xrefs, root)
    normalization_ledger, normalization_audit = (
        _normalize_legacy_annotation_formats(model, ec_annotation_source)
    )
    ledger.extend(normalization_ledger)

    mnx_metabolite_identity_audit: Counter[str] = Counter()
    for metabolite in model.metabolites:
        inchikeys = _values(metabolite.annotation.get("inchikey"))
        mnx_ids = _values(metabolite.annotation.get("metanetx.chemical"))
        exact_candidates = {
            mnx_by_inchikey[inchikey]
            for inchikey in inchikeys
            if inchikey in mnx_by_inchikey
        }
        if not inchikeys:
            mnx_metabolite_identity_audit["no_inchikey"] += 1
        elif mnx_ids:
            mnx_metabolite_identity_audit["existing_mnx_retained"] += 1
            if exact_candidates and mnx_ids.isdisjoint(exact_candidates):
                mnx_metabolite_identity_audit["existing_mnx_conflict_not_overwritten"] += 1
        elif inchikeys & ambiguous_mnx_inchikeys:
            mnx_metabolite_identity_audit["ambiguous_inchikey_not_added"] += 1
        elif len(exact_candidates) == 1:
            additions = _merge_annotation(
                metabolite, "metanetx.chemical", exact_candidates
            )
            mnx_ids |= additions
            mnx_metabolite_identity_audit["exact_unique_mnx_added"] += 1
            ledger.append(_ledger_row(
                "metabolite", metabolite.id, "metanetx.chemical", additions,
                "exact_unique_inchikey_to_mnx_identity", mnx_chem_prop_source,
                "MetaNetX/MNXref 4.5 chem_prop.tsv",
            ))
        elif not exact_candidates:
            mnx_metabolite_identity_audit["no_mnx_inchikey_match"] += 1
        else:
            mnx_metabolite_identity_audit["multiple_model_inchikey_candidates_not_added"] += 1
        allow_xref_fallback = (
            not mnx_ids
            and not (inchikeys & ambiguous_mnx_inchikeys)
            and not exact_candidates
        )
        if allow_xref_fallback:
            xref_status, xref_candidates = _resolve_unique_existing_xrefs(
                metabolite, CHEMICAL_PREFIXES, reverse_chem_indexes
            )
            if xref_status == "exact_unique_mnx_added_from_existing_xref":
                additions = _merge_annotation(
                    metabolite, "metanetx.chemical", xref_candidates
                )
                mnx_ids |= additions
                ledger.append(_ledger_row(
                    "metabolite", metabolite.id, "metanetx.chemical", additions,
                    "exact_unique_existing_xref_to_mnx_identity",
                    mnx_chem_source, "MetaNetX/MNXref 4.5 chem_xref.tsv",
                ))
            mnx_metabolite_identity_audit[xref_status] += 1
        for namespace, prefix in CHEMICAL_PREFIXES.items():
            candidates = {
                identifier
                for mnx_id in mnx_ids
                for identifier in chem_indexes[prefix].get(mnx_id, set())
            }
            if namespace == "kegg.compound":
                glycan_candidates = {
                    value for value in candidates if re.fullmatch(r"G\d+", value)
                }
                glycan_additions = _merge_annotation(
                    metabolite, "kegg.glycan", glycan_candidates
                )
                if glycan_additions:
                    ledger.append(_ledger_row(
                        "metabolite", metabolite.id, "kegg.glycan",
                        glycan_additions,
                        "metanetx_kegg_glycan_namespace_correction",
                        mnx_chem_source, "MetaNetX/MNXref 4.5",
                    ))
            if namespace == "biocyc":
                invalid_candidates = candidates - _normalize(namespace, candidates)
                legacy_additions = _merge_annotation(
                    metabolite,
                    "hx308.legacy_biocyc_alias",
                    invalid_candidates,
                )
                if not invalid_candidates.issubset(_values(
                    metabolite.annotation.get("hx308.legacy_biocyc_alias")
                )):
                    raise ValueError(
                        f"Could not preserve filtered BioCyc aliases for {metabolite.id}"
                    )
                normalization_audit[
                    "filtered_mnxref_biocyc_values_preserved"
                ] += len(invalid_candidates)
                if legacy_additions:
                    ledger.append(_ledger_row(
                        "metabolite", metabolite.id,
                        "hx308.legacy_biocyc_alias", legacy_additions,
                        "preserve_filtered_mnxref_biocyc_alias",
                        mnx_chem_source, "MetaNetX/MNXref 4.5",
                    ))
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

    mnx_reaction_xref_audit: Counter[str] = Counter()
    for reaction in model.reactions:
        mnx_ids = _values(reaction.annotation.get("metanetx.reaction"))
        if mnx_ids:
            mnx_reaction_xref_audit["existing_mnx_retained"] += 1
        else:
            xref_status, xref_candidates = _resolve_unique_existing_xrefs(
                reaction, REACTION_PREFIXES, reverse_reaction_indexes
            )
            if xref_status == "exact_unique_mnx_added_from_existing_xref":
                additions = _merge_annotation(
                    reaction, "metanetx.reaction", xref_candidates
                )
                mnx_ids |= additions
                ledger.append(_ledger_row(
                    "reaction", reaction.id, "metanetx.reaction", additions,
                    "exact_unique_existing_xref_to_mnx_identity",
                    mnx_reac_source, "MetaNetX/MNXref 4.5 reac_xref.tsv",
                ))
            mnx_reaction_xref_audit[xref_status] += 1
        for namespace, prefix in REACTION_PREFIXES.items():
            candidates = {
                identifier
                for mnx_id in mnx_ids
                for identifier in reaction_indexes[prefix].get(mnx_id, set())
            }
            if namespace == "kegg.reaction":
                variant_candidates = {
                    value for value in candidates
                    if re.fullmatch(r"R\d+#\d+", value)
                }
                variant_additions = _merge_annotation(
                    reaction, "hx308.legacy_kegg_reaction_variant",
                    variant_candidates,
                )
                if variant_additions:
                    ledger.append(_ledger_row(
                        "reaction", reaction.id,
                        "hx308.legacy_kegg_reaction_variant",
                        variant_additions,
                        "preserve_mnxref_local_kegg_variant_suffix",
                        mnx_reac_source, "MetaNetX/MNXref 4.5",
                    ))
            if namespace == "biocyc":
                invalid_candidates = candidates - _normalize(namespace, candidates)
                legacy_additions = _merge_annotation(
                    reaction,
                    "hx308.legacy_biocyc_alias",
                    invalid_candidates,
                )
                if not invalid_candidates.issubset(_values(
                    reaction.annotation.get("hx308.legacy_biocyc_alias")
                )):
                    raise ValueError(
                        f"Could not preserve filtered BioCyc aliases for {reaction.id}"
                    )
                normalization_audit[
                    "filtered_mnxref_biocyc_values_preserved"
                ] += len(invalid_candidates)
                if legacy_additions:
                    ledger.append(_ledger_row(
                        "reaction", reaction.id,
                        "hx308.legacy_biocyc_alias", legacy_additions,
                        "preserve_filtered_mnxref_biocyc_alias",
                        mnx_reac_source, "MetaNetX/MNXref 4.5",
                    ))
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
            "mnx_metabolite_identity_audit": dict(
                sorted(mnx_metabolite_identity_audit.items())
            ),
            "mnx_reaction_xref_audit": dict(
                sorted(mnx_reaction_xref_audit.items())
            ),
            "annotation_normalization_audit": dict(
                sorted(normalization_audit.items())
            ),
            "annotation_information_loss_count": 0,
            "mnx_inchikey_policy": (
                "Add MNXM only when an unannotated metabolite has an exact "
                "InChIKey with one unique MNXref 4.5 identity; ambiguous and "
                "conflicting existing annotations are retained unchanged."
            ),
            "mnx_reverse_xref_policy": (
                "For components still lacking MNX identities, add one only "
                "when every resolvable primary existing public xref is "
                "unambiguous and all resolved xrefs agree on one MNXref 4.5 ID."
            ),
            "annotation_normalization_policy": (
                "Normalize only mechanically unambiguous legacy formatting; "
                "every removed public-namespace string is retained verbatim "
                "in a correct or hx308.legacy namespace."
            ),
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
