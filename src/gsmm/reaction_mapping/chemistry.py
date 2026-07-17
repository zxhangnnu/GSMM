"""Pure reaction-chemistry identity helpers.

The helpers in this module deliberately do not read databases or mutate COBRA
models.  They provide exact, provenance-friendly primitives for comparing a
template equation with database chemistry while keeping compartment-aware
model identity separate from compartment-neutral biochemical identity.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Iterable, Mapping, TypeAlias


Coefficient: TypeAlias = int | float | str | Fraction
NeutralSignature: TypeAlias = tuple[tuple[str, Fraction], ...]
CompartmentSignature: TypeAlias = tuple[tuple[str, str, Fraction], ...]


@dataclass(frozen=True)
class StoichiometricTerm:
    """One full equation term before any proton/water filtering."""

    coefficient: Fraction
    compound_id: str
    compartment: str = ""


TermLike: TypeAlias = (
    StoichiometricTerm
    | tuple[Coefficient, str]
    | tuple[Coefficient, str, str]
)


@dataclass(frozen=True)
class ModelSeedCompoundAliasIndex:
    """Exact ModelSEED compound aliases; names are intentionally absent."""

    kegg: Mapping[str, frozenset[str]]
    bigg: Mapping[str, frozenset[str]]
    chebi: Mapping[str, frozenset[str]]

    def lookup(self, namespace: str, identifier: str) -> frozenset[str]:
        """Return every exact ModelSEED match for a supported alias."""
        canonical_namespace = namespace.strip().lower()
        mappings = {
            "kegg": self.kegg,
            "bigg": self.bigg,
            "chebi": self.chebi,
        }
        if canonical_namespace not in mappings:
            raise ValueError(f"Unsupported compound alias namespace: {namespace!r}")
        normalized = _normalize_alias(canonical_namespace, identifier)
        return mappings[canonical_namespace].get(normalized, frozenset())

    def unique(self, namespace: str, identifier: str) -> str | None:
        """Return the sole exact match, or ``None`` for missing/ambiguous IDs."""
        matches = self.lookup(namespace, identifier)
        return next(iter(matches)) if len(matches) == 1 else None


@dataclass(frozen=True)
class CoreStoichiometryMatch:
    """Exact core comparison with the complete candidate equation retained."""

    exact: bool
    compartment_aware: bool
    template_core_signature: NeutralSignature | CompartmentSignature
    candidate_core_signature: NeutralSignature | CompartmentSignature
    candidate_full_signature: NeutralSignature | CompartmentSignature
    template_terms: tuple[StoichiometricTerm, ...]
    candidate_terms: tuple[StoichiometricTerm, ...]


# Common exact identifiers for the proton and water states used by the current
# KEGG, ModelSEED, BiGG and ChEBI resources.  Other states are not silently
# treated as equivalent.
DEFAULT_PROTON_WATER_IDS = frozenset({
    "C00001",
    "C00080",
    "cpd00001",
    "cpd00067",
    "h2o",
    "h",
    "CHEBI:15377",
    "CHEBI:15378",
})


def _fraction(value: Coefficient) -> Fraction:
    if isinstance(value, Fraction):
        return value
    try:
        return Fraction(str(value))
    except (ValueError, ZeroDivisionError) as error:
        raise ValueError(f"Invalid stoichiometric coefficient: {value!r}") from error


def stoichiometric_terms(values: Iterable[TermLike]) -> tuple[StoichiometricTerm, ...]:
    """Normalize tuple terms without filtering or combining the full equation."""
    terms: list[StoichiometricTerm] = []
    for value in values:
        if isinstance(value, StoichiometricTerm):
            term = value
        elif len(value) == 2:
            coefficient, compound_id = value
            term = StoichiometricTerm(_fraction(coefficient), str(compound_id), "")
        elif len(value) == 3:
            coefficient, compound_id, compartment = value
            term = StoichiometricTerm(
                _fraction(coefficient), str(compound_id), str(compartment)
            )
        else:
            raise ValueError(f"Stoichiometric term must have 2 or 3 fields: {value!r}")
        if not term.compound_id.strip():
            raise ValueError("Stoichiometric compound ID cannot be empty")
        terms.append(replace(
            term,
            coefficient=_fraction(term.coefficient),
            compound_id=term.compound_id.strip(),
            compartment=term.compartment.strip(),
        ))
    return tuple(terms)


def _canonical_vector(
    values: Mapping[object, Fraction],
) -> tuple[tuple[object, Fraction], ...]:
    combined = {key: value for key, value in values.items() if value}
    if not combined:
        return ()
    first_key = sorted(combined)[0]
    scale = abs(combined[first_key])
    forward = tuple(sorted((key, value / scale) for key, value in combined.items()))
    reverse = tuple((key, -value) for key, value in forward)
    return min(forward, reverse)


def canonical_neutral_signature(values: Iterable[TermLike]) -> NeutralSignature:
    """Return orientation/scale-independent chemistry without compartments."""
    combined: dict[str, Fraction] = {}
    for term in stoichiometric_terms(values):
        combined[term.compound_id] = (
            combined.get(term.compound_id, Fraction()) + term.coefficient
        )
    return tuple(
        (str(key), coefficient)
        for key, coefficient in _canonical_vector(combined)
    )


def canonical_compartment_signature(
    values: Iterable[TermLike],
) -> CompartmentSignature:
    """Return a model-identity signature that never cancels across compartments."""
    combined: dict[tuple[str, str], Fraction] = {}
    for term in stoichiometric_terms(values):
        key = (term.compound_id, term.compartment)
        combined[key] = combined.get(key, Fraction()) + term.coefficient
    return tuple(
        (str(key[0]), str(key[1]), coefficient)
        for key, coefficient in _canonical_vector(combined)
    )


def parse_template_chemistry_signature(
    value: str,
    *,
    default_compartment: str = "",
) -> tuple[StoichiometricTerm, ...]:
    """Parse ``-1*C00001;1*C00014`` template-ledger chemistry.

    An optional ``@compartment`` suffix is accepted for compartmented ledgers.
    The original coefficient and every participant are retained.
    """
    if not value.strip():
        return ()
    terms: list[StoichiometricTerm] = []
    for token in value.split(";"):
        coefficient_text, separator, identity = token.strip().partition("*")
        if not separator or not coefficient_text or not identity:
            raise ValueError(f"Invalid template chemistry token: {token!r}")
        compound_id, compartment = identity, default_compartment
        if "@" in identity:
            compound_id, compartment = identity.rsplit("@", 1)
        terms.append(StoichiometricTerm(
            _fraction(coefficient_text), compound_id.strip(), compartment.strip()
        ))
    return stoichiometric_terms(terms)


def _normalize_alias(namespace: str, identifier: str) -> str:
    value = identifier.strip()
    if namespace == "kegg":
        return value.upper()
    if namespace == "chebi":
        number = value.upper().removeprefix("CHEBI:").strip()
        return f"CHEBI:{number}"
    return value  # BiGG aliases are exact and case-sensitive.


def build_modelseed_compound_alias_index(
    rows: Iterable[Mapping[str, str]],
) -> ModelSeedCompoundAliasIndex:
    """Index only exact KEGG/BiGG/ChEBI aliases from ModelSEED rows.

    The ``name`` and ``abbreviation`` columns are never consulted.  An alias
    may validly map to multiple ModelSEED protonation/generic states; callers
    must require :meth:`ModelSeedCompoundAliasIndex.unique` before automatic
    identity transfer.
    """
    indexes: dict[str, dict[str, set[str]]] = {
        "kegg": {},
        "bigg": {},
        "chebi": {},
    }
    seen_compounds: set[str] = set()
    for row in rows:
        compound_id = str(row.get("id", "")).strip()
        if not compound_id:
            raise ValueError("ModelSEED compound row has an empty ID")
        if compound_id in seen_compounds:
            raise ValueError(f"Duplicate ModelSEED compound row: {compound_id}")
        seen_compounds.add(compound_id)
        for segment in str(row.get("aliases", "")).split("|"):
            raw_namespace, separator, raw_values = segment.partition(":")
            namespace = raw_namespace.strip().lower()
            if not separator or namespace not in indexes:
                continue
            for raw_identifier in raw_values.split(";"):
                if not raw_identifier.strip():
                    continue
                identifier = _normalize_alias(namespace, raw_identifier)
                indexes[namespace].setdefault(identifier, set()).add(compound_id)
    return ModelSeedCompoundAliasIndex(
        kegg={key: frozenset(value) for key, value in indexes["kegg"].items()},
        bigg={key: frozenset(value) for key, value in indexes["bigg"].items()},
        chebi={key: frozenset(value) for key, value in indexes["chebi"].items()},
    )


def match_core_stoichiometry(
    template: Iterable[TermLike],
    candidate: Iterable[TermLike],
    *,
    ignored_compound_ids: Iterable[str] = DEFAULT_PROTON_WATER_IDS,
    compartment_aware: bool = False,
) -> CoreStoichiometryMatch:
    """Compare exact non-H+/H2O participants and retain the full candidate.

    Filtering is only for candidate selection.  ``candidate_terms`` and
    ``candidate_full_signature`` always include H+/H2O so the caller can run a
    final formula/charge balance on the complete database equation.
    """
    template_terms = stoichiometric_terms(template)
    candidate_terms = stoichiometric_terms(candidate)
    ignored = frozenset(str(value).strip() for value in ignored_compound_ids)
    template_core = tuple(
        term for term in template_terms if term.compound_id not in ignored
    )
    candidate_core = tuple(
        term for term in candidate_terms if term.compound_id not in ignored
    )
    signature = (
        canonical_compartment_signature
        if compartment_aware
        else canonical_neutral_signature
    )
    template_signature = signature(template_core)
    candidate_signature = signature(candidate_core)
    full_signature = signature(candidate_terms)
    return CoreStoichiometryMatch(
        exact=bool(template_signature) and template_signature == candidate_signature,
        compartment_aware=compartment_aware,
        template_core_signature=template_signature,
        candidate_core_signature=candidate_signature,
        candidate_full_signature=full_signature,
        template_terms=template_terms,
        candidate_terms=candidate_terms,
    )
