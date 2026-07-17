"""Memory-bounded, exact-only cross-checks against MetaNetX/MNXref.

MNXref reconciles identifiers and supplies compartmentalized *undirected*
reaction equations.  This module therefore treats MNXref as corroborating
chemistry evidence only: it never infers or transfers reaction direction.

Only caller-requested external identifiers are retained while the potentially
large ``chem_xref.tsv`` and ``reac_xref.tsv`` files are streamed.  Mappings
must be one-to-one within the requested set.  A split (one external identifier
to several MNX identifiers) or merge (several requested identifiers to one MNX
identifier) remains explicitly ambiguous.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Iterable, Mapping

from gsmm.reaction_mapping.chemistry import (
    StoichiometricTerm,
    TermLike,
    canonical_neutral_signature,
    stoichiometric_terms,
)


DIRECTION_DISCLAIMER = (
    "MNXref reac_prop equations are undirected; this cross-check provides no "
    "reaction-direction evidence."
)

_EQUATION_TERM = re.compile(
    r"^(?P<coefficient>\S+)\s+(?P<compound>[A-Za-z0-9_]+)"
    r"@(?P<compartment>[A-Za-z0-9_]+)$"
)


@dataclass(frozen=True)
class XrefResolution:
    """Exact mapping state for one requested external identifier."""

    external_id: str
    candidate_mnx_ids: tuple[str, ...]
    status: str
    mnx_id: str | None

    @property
    def is_one_to_one(self) -> bool:
        return self.status == "one_to_one"


@dataclass(frozen=True)
class MnxReactionProperty:
    """The fields required from one MNXref ``reac_prop.tsv`` row."""

    mnx_id: str
    equation: str
    terms: tuple[StoichiometricTerm, ...] | None
    reference: str
    ec_codes: tuple[str, ...]
    balanced: bool
    transport: bool
    equation_parse_status: str
    equation_is_undirected: bool = True


@dataclass(frozen=True)
class MnxChemicalProperty:
    """Formula and charge evidence from one MNXref ``chem_prop.tsv`` row."""

    mnx_id: str
    name: str
    reference: str
    formula: str | None
    charge: int | None


@dataclass(frozen=True)
class MnxrefResources:
    """The requested, small in-memory slice of the four MNXref tables."""

    reaction_xrefs: Mapping[str, XrefResolution]
    chemical_xrefs: Mapping[str, XrefResolution]
    reactions: Mapping[str, MnxReactionProperty]
    chemicals: Mapping[str, MnxChemicalProperty]


@dataclass(frozen=True)
class MnxrefCrosscheckEvidence:
    """Conservative result of comparing one external equation with MNXref."""

    reaction_external_id: str
    mnx_reaction_id: str | None
    compound_resolutions: tuple[XrefResolution, ...]
    equation_match: bool | None
    balanced: bool | None
    transport: bool | None
    state: str
    direction_supported: bool = False
    direction_note: str = DIRECTION_DISCLAIMER


def _requested_ids(values: Iterable[str]) -> frozenset[str]:
    requested = frozenset(str(value).strip() for value in values)
    if "" in requested:
        raise ValueError("Requested MNXref external identifiers cannot be empty")
    return requested


def resolve_exact_xrefs(
    path: Path,
    external_ids: Iterable[str],
) -> dict[str, XrefResolution]:
    """Stream an MNXref xref table and resolve only requested exact IDs.

    The returned mapping contains every requested ID, including missing and
    ambiguous IDs.  Descriptions and all unrequested rows are discarded.
    """

    requested = _requested_ids(external_ids)
    candidates: dict[str, set[str]] = {identifier: set() for identifier in requested}
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row or not row[0] or row[0].startswith("#"):
                continue
            if len(row) < 2:
                raise ValueError(f"Malformed MNXref xref row at {path}:{line_number}")
            external_id = row[0].strip()
            if external_id not in requested:
                continue
            mnx_id = row[1].strip()
            if not mnx_id:
                raise ValueError(f"Empty MNXref target at {path}:{line_number}")
            candidates[external_id].add(mnx_id)

    reverse: dict[str, set[str]] = {}
    for external_id, mnx_ids in candidates.items():
        for mnx_id in mnx_ids:
            reverse.setdefault(mnx_id, set()).add(external_id)

    resolutions: dict[str, XrefResolution] = {}
    for external_id in sorted(requested):
        mnx_ids = tuple(sorted(candidates[external_id]))
        split = len(mnx_ids) > 1
        merge = any(len(reverse[mnx_id]) > 1 for mnx_id in mnx_ids)
        if not mnx_ids:
            status = "missing"
        elif split and merge:
            status = "ambiguous_split_and_merge"
        elif split:
            status = "ambiguous_split"
        elif merge:
            status = "ambiguous_merge"
        else:
            status = "one_to_one"
        resolutions[external_id] = XrefResolution(
            external_id=external_id,
            candidate_mnx_ids=mnx_ids,
            status=status,
            mnx_id=mnx_ids[0] if status == "one_to_one" else None,
        )
    return resolutions


def _parse_boolean_marker(value: str, *, true_marker: str, field: str) -> bool:
    marker = value.strip()
    if marker in {true_marker, "true", "1"}:
        return True
    if marker in {"", "false", "0"}:
        return False
    raise ValueError(f"Unexpected MNXref {field} marker: {value!r}")


def parse_undirected_equation(
    equation: str,
) -> tuple[tuple[StoichiometricTerm, ...] | None, str]:
    """Parse a numeric MNXref equation without assigning biological direction.

    Signed coefficients are an internal comparison convention only (left is
    negative and right is positive).  Symbolic polymer coefficients are kept
    out of exact matching and reported as ``symbolic_coefficient``.
    """

    if equation.count("=") != 1:
        return None, "invalid_equation_separator"
    left, right = equation.split("=", 1)
    terms: list[StoichiometricTerm] = []
    for sign, side in ((-1, left), (1, right)):
        if not side.strip():
            continue
        for raw_term in side.split("+"):
            match = _EQUATION_TERM.fullmatch(raw_term.strip())
            if match is None:
                return None, "invalid_term"
            coefficient_text = match.group("coefficient")
            try:
                coefficient = Fraction(coefficient_text)
            except (ValueError, ZeroDivisionError):
                return None, "symbolic_coefficient"
            terms.append(StoichiometricTerm(
                coefficient=sign * coefficient,
                compound_id=match.group("compound"),
                compartment=match.group("compartment"),
            ))
    return tuple(terms), "parsed_numeric"


def load_reaction_properties(
    path: Path,
    mnx_ids: Iterable[str],
) -> dict[str, MnxReactionProperty]:
    """Stream ``reac_prop.tsv`` and retain the requested MNXR records."""

    requested = _requested_ids(mnx_ids)
    records: dict[str, MnxReactionProperty] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row or not row[0] or row[0].startswith("#"):
                continue
            if len(row) < 6:
                raise ValueError(f"Malformed MNXref reac_prop row at {path}:{line_number}")
            mnx_id = row[0].strip()
            if mnx_id not in requested:
                continue
            if mnx_id in records:
                raise ValueError(f"Duplicate MNXref reaction property: {mnx_id}")
            equation = row[1].strip()
            terms, parse_status = parse_undirected_equation(equation)
            records[mnx_id] = MnxReactionProperty(
                mnx_id=mnx_id,
                equation=equation,
                terms=terms,
                reference=row[2].strip(),
                ec_codes=tuple(sorted(filter(
                    None, (item.strip() for item in row[3].split(";"))
                ))),
                balanced=_parse_boolean_marker(row[4], true_marker="B", field="balanced"),
                transport=_parse_boolean_marker(row[5], true_marker="T", field="transport"),
                equation_parse_status=parse_status,
            )
    return records


def load_chemical_properties(
    path: Path,
    mnx_ids: Iterable[str],
) -> dict[str, MnxChemicalProperty]:
    """Stream ``chem_prop.tsv`` and retain formula/charge for requested MNXM IDs."""

    requested = _requested_ids(mnx_ids)
    records: dict[str, MnxChemicalProperty] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row or not row[0] or row[0].startswith("#"):
                continue
            if len(row) < 5:
                raise ValueError(f"Malformed MNXref chem_prop row at {path}:{line_number}")
            mnx_id = row[0].strip()
            if mnx_id not in requested:
                continue
            if mnx_id in records:
                raise ValueError(f"Duplicate MNXref chemical property: {mnx_id}")
            formula = row[3].strip() or None
            charge_text = row[4].strip()
            try:
                charge = int(charge_text) if charge_text else None
            except ValueError as error:
                raise ValueError(
                    f"Invalid MNXref charge at {path}:{line_number}: {charge_text!r}"
                ) from error
            records[mnx_id] = MnxChemicalProperty(
                mnx_id=mnx_id,
                name=row[1].strip(),
                reference=row[2].strip(),
                formula=formula,
                charge=charge,
            )
    return records


def load_mnxref_resources(
    *,
    chem_xref_path: Path,
    chem_prop_path: Path,
    reac_xref_path: Path,
    reac_prop_path: Path,
    reaction_external_ids: Iterable[str],
    chemical_external_ids: Iterable[str],
) -> MnxrefResources:
    """Load the exact, caller-requested slice needed for cross-checking."""

    reaction_xrefs = resolve_exact_xrefs(reac_xref_path, reaction_external_ids)
    chemical_xrefs = resolve_exact_xrefs(chem_xref_path, chemical_external_ids)
    reaction_mnx_ids = {
        mnx_id
        for resolution in reaction_xrefs.values()
        for mnx_id in resolution.candidate_mnx_ids
    }
    chemical_mnx_ids = {
        mnx_id
        for resolution in chemical_xrefs.values()
        for mnx_id in resolution.candidate_mnx_ids
    }
    return MnxrefResources(
        reaction_xrefs=reaction_xrefs,
        chemical_xrefs=chemical_xrefs,
        reactions=load_reaction_properties(reac_prop_path, reaction_mnx_ids),
        chemicals=load_chemical_properties(chem_prop_path, chemical_mnx_ids),
    )


def crosscheck_reaction(
    resources: MnxrefResources,
    reaction_external_id: str,
    external_terms: Iterable[TermLike],
) -> MnxrefCrosscheckEvidence:
    """Cross-check one equation, requiring exact one-to-one identifiers.

    For a non-transport reaction, compartment-neutral undirected signatures are
    compared.  A transport equation requires an explicit mapping from model
    compartments to MNXref generic compartments; this module intentionally does
    not guess that mapping and returns a review state instead.
    """

    reaction_resolution = resources.reaction_xrefs.get(reaction_external_id)
    if reaction_resolution is None:
        raise KeyError(f"Reaction external ID was not requested: {reaction_external_id}")
    if not reaction_resolution.is_one_to_one:
        return MnxrefCrosscheckEvidence(
            reaction_external_id=reaction_external_id,
            mnx_reaction_id=None,
            compound_resolutions=(),
            equation_match=None,
            balanced=None,
            transport=None,
            state=f"reaction_xref_{reaction_resolution.status}",
        )

    mnx_reaction_id = reaction_resolution.mnx_id
    assert mnx_reaction_id is not None
    reaction = resources.reactions.get(mnx_reaction_id)
    if reaction is None:
        return MnxrefCrosscheckEvidence(
            reaction_external_id=reaction_external_id,
            mnx_reaction_id=mnx_reaction_id,
            compound_resolutions=(),
            equation_match=None,
            balanced=None,
            transport=None,
            state="reaction_property_missing",
        )

    source_terms = stoichiometric_terms(external_terms)
    compound_resolutions: list[XrefResolution] = []
    mapped_terms: list[StoichiometricTerm] = []
    for term in source_terms:
        resolution = resources.chemical_xrefs.get(term.compound_id)
        if resolution is None:
            raise KeyError(f"Chemical external ID was not requested: {term.compound_id}")
        compound_resolutions.append(resolution)
        if resolution.is_one_to_one:
            assert resolution.mnx_id is not None
            mapped_terms.append(StoichiometricTerm(
                coefficient=term.coefficient,
                compound_id=resolution.mnx_id,
                compartment=term.compartment,
            ))

    unique_by_external_id = {
        resolution.external_id: resolution for resolution in compound_resolutions
    }
    unique_resolutions = tuple(
        unique_by_external_id[identifier]
        for identifier in sorted(unique_by_external_id)
    )
    ambiguous = [item for item in unique_resolutions if not item.is_one_to_one]
    if ambiguous:
        states = ",".join(f"{item.external_id}:{item.status}" for item in ambiguous)
        return MnxrefCrosscheckEvidence(
            reaction_external_id=reaction_external_id,
            mnx_reaction_id=mnx_reaction_id,
            compound_resolutions=unique_resolutions,
            equation_match=None,
            balanced=reaction.balanced,
            transport=reaction.transport,
            state=f"compound_xref_ambiguous[{states}]",
        )
    if reaction.terms is None:
        return MnxrefCrosscheckEvidence(
            reaction_external_id=reaction_external_id,
            mnx_reaction_id=mnx_reaction_id,
            compound_resolutions=unique_resolutions,
            equation_match=None,
            balanced=reaction.balanced,
            transport=reaction.transport,
            state=f"reaction_equation_{reaction.equation_parse_status}",
        )
    if reaction.transport:
        return MnxrefCrosscheckEvidence(
            reaction_external_id=reaction_external_id,
            mnx_reaction_id=mnx_reaction_id,
            compound_resolutions=unique_resolutions,
            equation_match=None,
            balanced=reaction.balanced,
            transport=True,
            state="transport_requires_explicit_compartment_crosswalk",
        )

    equation_match = (
        canonical_neutral_signature(mapped_terms)
        == canonical_neutral_signature(reaction.terms)
    )
    return MnxrefCrosscheckEvidence(
        reaction_external_id=reaction_external_id,
        mnx_reaction_id=mnx_reaction_id,
        compound_resolutions=unique_resolutions,
        equation_match=equation_match,
        balanced=reaction.balanced,
        transport=False,
        state="exact_undirected_chemistry_match" if equation_match else "equation_mismatch",
    )
