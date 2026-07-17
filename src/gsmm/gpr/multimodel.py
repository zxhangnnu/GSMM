"""SBML-level audit and conservative crosswalks for reference GPR templates.

This module intentionally separates three concepts:

* a reference Boolean rule, which is preserved verbatim as evidence;
* a biochemical reaction crosswalk, which links templates but not genes; and
* HX-308 candidate genes, which remain candidates until manual adjudication.

In particular, a shared KO or EC number never creates a final AND/OR rule.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


GENE_TOKEN = re.compile(r"[A-Za-z0-9_.:-]+")
EC_PATTERN = re.compile(r"\d+\.\d+\.\d+\.[0-9-]+")
SBML_ESCAPE = re.compile(r"__(\d+)__")


def local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def local_attribute(element: ET.Element, name: str, default: str = "") -> str:
    for key, value in element.attrib.items():
        if local_name(key) == name:
            return value
    return default


def direct_child(element: ET.Element, name: str) -> ET.Element | None:
    return next((child for child in element if local_name(child.tag) == name), None)


def decode_sbml_identifier(value: str) -> str:
    return SBML_ESCAPE.sub(lambda match: chr(int(match.group(1))), value)


def normalize_reaction_id(value: str) -> str:
    decoded = decode_sbml_identifier(value)
    return decoded[2:] if decoded.startswith("R_") else decoded


def normalize_metabolite_id(value: str) -> tuple[str, str]:
    decoded = decode_sbml_identifier(value)
    if decoded.startswith("M_"):
        decoded = decoded[2:]
    bracket = re.match(r"^(.*)\[([^]]+)]$", decoded)
    if bracket:
        return bracket.group(1), bracket.group(2)
    suffix = re.match(r"^(.*)_([a-z][a-z0-9]*)$", decoded)
    if suffix:
        return suffix.group(1), suffix.group(2)
    return decoded, ""


def annotation_resources(element: ET.Element | None) -> dict[str, set[str]]:
    resources: dict[str, set[str]] = defaultdict(set)
    if element is None:
        return {}
    annotation = direct_child(element, "annotation")
    if annotation is None:
        return {}
    for descendant in annotation.iter():
        resource = local_attribute(descendant, "resource")
        if not resource:
            continue
        match = re.search(
            r"identifiers\.org/(?:registry/)?([^/:]+)[/:]([^?#]+)", resource,
            flags=re.IGNORECASE,
        )
        if match:
            resources[match.group(1).lower()].add(match.group(2))
    return dict(resources)


def notes_fields(element: ET.Element) -> dict[str, list[str]]:
    fields: dict[str, list[str]] = defaultdict(list)
    notes = direct_child(element, "notes")
    if notes is None:
        return {}
    for paragraph in notes.iter():
        if local_name(paragraph.tag) != "p":
            continue
        text = "".join(paragraph.itertext()).strip()
        if ":" in text:
            key, value = text.split(":", 1)
            fields[key.strip().upper()].append(value.strip())
    return dict(fields)


def extract_gpr_genes(rule: str) -> tuple[str, ...]:
    genes = {
        token
        for token in GENE_TOKEN.findall(rule)
        if token.lower() not in {"and", "or"}
    }
    return tuple(sorted(genes))


def boolean_profile(rule: str) -> str:
    if not rule.strip():
        return "no_gpr"
    genes = extract_gpr_genes(rule)
    has_and = bool(re.search(r"(?i)(?<![A-Za-z0-9_.])and(?![A-Za-z0-9_.])", rule))
    has_or = bool(re.search(r"(?i)(?<![A-Za-z0-9_.])or(?![A-Za-z0-9_.])", rule))
    structure = "mixed" if has_and and has_or else "and_only" if has_and else "or_only" if has_or else "single"
    return f"{structure}:leaves={len(genes)}"


def _association_text(element: ET.Element, gene_products: dict[str, str]) -> str:
    kind = local_name(element.tag)
    if kind == "geneProductRef":
        identifier = local_attribute(element, "geneProduct")
        return gene_products.get(identifier, identifier.removeprefix("G_"))
    children = [child for child in element if local_name(child.tag) in {"and", "or", "geneProductRef"}]
    if kind in {"and", "or"}:
        parts = [_association_text(child, gene_products) for child in children]
        return "(" + f" {kind} ".join(parts) + ")"
    if len(children) == 1:
        return _association_text(children[0], gene_products)
    return ""


def reaction_gpr(reaction: ET.Element, gene_products: dict[str, str]) -> str:
    for descendant in reaction.iter():
        if local_name(descendant.tag) == "geneProductAssociation":
            expression = _association_text(descendant, gene_products)
            if expression.startswith("(") and expression.endswith(")"):
                expression = expression[1:-1]
            return expression
    values = notes_fields(reaction).get("GENE_ASSOCIATION", [])
    return values[0] if values else ""


def _canonical_signature(stoichiometry: dict[str, float]) -> str:
    nonzero = {key: value for key, value in stoichiometry.items() if abs(value) > 1e-12}
    if not nonzero:
        return ""
    scale = min(abs(value) for value in nonzero.values())

    def render(sign: float) -> str:
        parts = []
        for key, value in sorted(nonzero.items()):
            normalized = sign * value / scale
            parts.append(f"{normalized:.6g}*{key}")
        return ";".join(parts)

    forward = render(1.0)
    reverse = render(-1.0)
    return min(forward, reverse)


@dataclass(frozen=True)
class ReactionTemplate:
    model_id: str
    reaction_id: str
    reaction_name: str
    reversible: bool
    compartments: tuple[str, ...]
    gpr: str
    genes: tuple[str, ...]
    boolean_profile: str
    kegg_reactions: tuple[str, ...]
    ec_numbers: tuple[str, ...]
    metanetx_reactions: tuple[str, ...]
    bigg_reactions: tuple[str, ...]
    biocyc_reactions: tuple[str, ...]
    chemistry_signature: str
    compartmented_signature: str
    identifier_signature: str
    compartmented_identifier_signature: str
    metabolite_count: int

    @property
    def key(self) -> tuple[str, str]:
        return self.model_id, self.reaction_id


@dataclass(frozen=True)
class ModelAudit:
    model_id: str
    reactions: tuple[ReactionTemplate, ...]
    species_count: int
    species_without_id: int
    declared_gene_products: int


def _ids(resources: dict[str, set[str]], *names: str) -> set[str]:
    values: set[str] = set()
    for name in names:
        values.update(resources.get(name, set()))
    return values


def parse_sbml_templates(path: Path, model_id: str) -> ModelAudit:
    root = ET.parse(path).getroot()
    model = next(element for element in root.iter() if local_name(element.tag) == "model")

    gene_products: dict[str, str] = {}
    for element in model.iter():
        if local_name(element.tag) != "geneProduct":
            continue
        identifier = local_attribute(element, "id")
        label = local_attribute(element, "label") or local_attribute(element, "name") or identifier
        if identifier:
            gene_products[identifier] = label

    species_elements = [element for element in model.iter() if local_name(element.tag) == "species"]
    species_keys: dict[str, tuple[str, str, str]] = {}
    for element in species_elements:
        identifier = local_attribute(element, "id")
        if not identifier:
            continue
        base, identifier_compartment = normalize_metabolite_id(identifier)
        compartment = local_attribute(element, "compartment") or identifier_compartment
        resources = annotation_resources(element)
        identity = (
            next(iter(sorted(_ids(resources, "kegg.compound"))), "")
            or next(iter(sorted(_ids(resources, "metanetx.chemical"))), "")
            or next(iter(sorted(_ids(resources, "bigg.metabolite"))), "")
            or base
        )
        species_keys[identifier] = (identity, base, compartment)

    reactions: list[ReactionTemplate] = []
    list_of_reactions = next(
        element for element in model.iter() if local_name(element.tag) == "listOfReactions"
    )
    for reaction in list_of_reactions:
        if local_name(reaction.tag) != "reaction":
            continue
        reaction_id = normalize_reaction_id(local_attribute(reaction, "id"))
        resources = annotation_resources(reaction)
        notes = notes_fields(reaction)
        ec_numbers = _ids(resources, "ec-code")
        for value in notes.get("EC NUMBER", []):
            ec_numbers.update(EC_PATTERN.findall(value))

        uncompartmented: dict[str, float] = defaultdict(float)
        compartmented: dict[str, float] = defaultdict(float)
        identifiers: dict[str, float] = defaultdict(float)
        compartmented_identifiers: dict[str, float] = defaultdict(float)
        compartments: set[str] = set()
        for list_name, sign in (("listOfReactants", -1.0), ("listOfProducts", 1.0)):
            species_list = direct_child(reaction, list_name)
            if species_list is None:
                continue
            for species_reference in species_list:
                if local_name(species_reference.tag) != "speciesReference":
                    continue
                species_id = local_attribute(species_reference, "species")
                coefficient = float(local_attribute(species_reference, "stoichiometry", "1")) * sign
                fallback_base, fallback_compartment = normalize_metabolite_id(species_id)
                identity, normalized_id, compartment = species_keys.get(
                    species_id, (fallback_base, fallback_base, fallback_compartment)
                )
                uncompartmented[identity] += coefficient
                compartmented[f"{identity}@{compartment}"] += coefficient
                identifiers[normalized_id] += coefficient
                compartmented_identifiers[f"{normalized_id}@{compartment}"] += coefficient
                if compartment:
                    compartments.add(compartment)

        gpr = reaction_gpr(reaction, gene_products)
        reactions.append(ReactionTemplate(
            model_id=model_id,
            reaction_id=reaction_id,
            reaction_name=local_attribute(reaction, "name"),
            reversible=local_attribute(reaction, "reversible", "false").lower() == "true",
            compartments=tuple(sorted(compartments)),
            gpr=gpr,
            genes=extract_gpr_genes(gpr),
            boolean_profile=boolean_profile(gpr),
            kegg_reactions=tuple(sorted(_ids(resources, "kegg.reaction"))),
            ec_numbers=tuple(sorted(ec_numbers)),
            metanetx_reactions=tuple(sorted(_ids(resources, "metanetx.reaction"))),
            bigg_reactions=tuple(sorted(_ids(resources, "bigg.reaction"))),
            biocyc_reactions=tuple(sorted(_ids(resources, "biocyc"))),
            chemistry_signature=_canonical_signature(uncompartmented),
            compartmented_signature=_canonical_signature(compartmented),
            identifier_signature=_canonical_signature(identifiers),
            compartmented_identifier_signature=_canonical_signature(compartmented_identifiers),
            metabolite_count=len(uncompartmented),
        ))
    return ModelAudit(
        model_id=model_id,
        reactions=tuple(reactions),
        species_count=len(species_elements),
        species_without_id=len(species_elements) - len(species_keys),
        declared_gene_products=len(gene_products) or len({gene for reaction in reactions for gene in reaction.genes}),
    )


class _UnionFind:
    def __init__(self, items: Iterable[tuple[str, str]]) -> None:
        self.parent = {item: item for item in items}

    def find(self, item: tuple[str, str]) -> tuple[str, str]:
        root = item
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[item] != item:
            parent = self.parent[item]
            self.parent[item] = root
            item = parent
        return root

    def union(self, left: tuple[str, str], right: tuple[str, str]) -> None:
        left_root, right_root = self.find(left), self.find(right)
        if left_root != right_root:
            self.parent[max(left_root, right_root)] = min(left_root, right_root)


def crosswalk_reaction_clusters(
    reactions: Iterable[ReactionTemplate],
) -> tuple[dict[tuple[str, str], str], dict[str, dict[str, object]]]:
    """Cluster reactions only on strong identifiers or exact chemistry.

    EC-only matches are deliberately excluded because EC equality is too broad
    to establish reaction identity or transfer a Boolean complex structure.
    """
    reaction_list = list(reactions)
    by_key = {reaction.key: reaction for reaction in reaction_list}
    union_find = _UnionFind(by_key)
    indexes: dict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)
    for reaction in reaction_list:
        for value in reaction.kegg_reactions:
            indexes[("kegg", value)].append(reaction.key)
        for value in reaction.metanetx_reactions:
            indexes[("metanetx", value)].append(reaction.key)
        if reaction.metabolite_count >= 2 and reaction.chemistry_signature:
            indexes[("exact_chemistry", reaction.chemistry_signature)].append(reaction.key)
        if reaction.metabolite_count >= 2 and reaction.identifier_signature:
            indexes[("normalized_id_chemistry", reaction.identifier_signature)].append(reaction.key)
        indexes[("reaction_id", normalize_reaction_id(reaction.reaction_id))].append(reaction.key)

    basis_by_pair: dict[frozenset[tuple[str, str]], set[str]] = defaultdict(set)
    for (basis, _), members in indexes.items():
        models = {member[0] for member in members}
        if len(models) < 2:
            continue
        for left_index, left in enumerate(members):
            for right in members[left_index + 1:]:
                if left[0] == right[0]:
                    continue
                union_find.union(left, right)
                basis_by_pair[frozenset((left, right))].add(basis)

    components: dict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)
    for key in by_key:
        components[union_find.find(key)].append(key)
    ordered_components = sorted(
        (sorted(members) for members in components.values()),
        key=lambda members: members[0],
    )
    cluster_for_reaction: dict[tuple[str, str], str] = {}
    cluster_summaries: dict[str, dict[str, object]] = {}
    for index, members in enumerate(ordered_components, 1):
        cluster_id = f"RCW{index:05d}"
        for member in members:
            cluster_for_reaction[member] = cluster_id
        bases: set[str] = set()
        for left_index, left in enumerate(members):
            for right in members[left_index + 1:]:
                bases.update(basis_by_pair.get(frozenset((left, right)), set()))
        profiles = {by_key[member].boolean_profile for member in members}
        gpr_presence = {bool(by_key[member].gpr) for member in members}
        if len(gpr_presence) > 1:
            conflict = "gpr_presence_conflict"
        elif len(profiles) > 1:
            conflict = "boolean_profile_conflict"
        else:
            conflict = "no_profile_conflict"
        cluster_summaries[cluster_id] = {
            "members": members,
            "models": sorted({member[0] for member in members}),
            "crosswalk_bases": sorted(bases),
            "boolean_profiles": sorted(profiles),
            "gpr_conflict": conflict,
        }
    return cluster_for_reaction, cluster_summaries


LIPID_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("PUFA_synthase", re.compile(r"pufa|pks pathway|polyketide synthase|polyunsatur", re.I)),
    (
        "FAS",
        re.compile(
            r"fatty acid synthase|fatty acid biosynth|acetyl.?coa carboxylase|malonyl.*acp|"
            r"(?:oxo|keto)acyl.*acp|hydroxyacyl.*acp|enoyl.*acp",
            re.I,
        ),
    ),
    ("ELO", re.compile(r"elongas|3oacoasc", re.I)),
    ("DES", re.compile(r"desatur|d[0-9]+des", re.I)),
    (
        "TAG",
        re.compile(
            r"triacyl|triglycer|dgat|diacylglycerol acyltransfer|glycerol.?3.?phosphate acyltransfer|"
            r"phosphatidate phosphatase",
            re.I,
        ),
    ),
    ("PL", re.compile(r"phospholip|phosphatid|cardiolip|lysophosph|cdp.?diacyl", re.I)),
    ("lipolysis", re.compile(r"\b(?:lipase|esterase)\b|lipol|thioesterase", re.I)),
    (
        "beta_oxidation",
        re.compile(r"beta.?oxid|fatty acid oxid|acyl.?coa oxidase|enoyl.?coa hydrat|thiolase", re.I),
    ),
)


def lipid_categories(reaction: ReactionTemplate) -> tuple[str, ...]:
    text = f"{reaction.reaction_id} {reaction.reaction_name}"
    return tuple(category for category, pattern in LIPID_PATTERNS if pattern.search(text))
