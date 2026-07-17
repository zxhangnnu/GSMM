#!/usr/bin/env python3
"""Cross-check every disabled HX-308 reaction against MNXref 4.5.

This is an evidence audit, not a model patch.  It uses only exact source,
BiGG, KEGG and MNX identifiers and never joins on names.  MNXref equations are
undirected, so their direction is never copied to reaction bounds.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Mapping


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cobra.io import read_sbml_model  # noqa: E402

from gsmm.reaction_mapping.chemistry import (  # noqa: E402
    StoichiometricTerm,
    parse_template_chemistry_signature,
)
from gsmm.reaction_mapping.mnxref import (  # noqa: E402
    MnxrefResources,
    XrefResolution,
    crosscheck_reaction,
    load_chemical_properties,
    load_reaction_properties,
    resolve_exact_xrefs,
)


FIELDS = (
    "model_reaction_id",
    "source_model",
    "source_reaction_id",
    "reaction_cluster_id",
    "template_reaction_id",
    "template_chemistry_signature",
    "reaction_external_ids",
    "reaction_xref",
    "mnx_reaction_id",
    "compound_external_ids",
    "compound_xref",
    "mnx_compound_ids",
    "equation_match",
    "balanced",
    "transport",
    "direction_supported",
    "state",
)

_KEGG_COMPOUND = re.compile(r"C\d{5}")
_MNX_COMPOUND = re.compile(r"MNXM\d+")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _split_identifiers(value: object) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, (list, tuple, set)):
        values = (str(item).strip() for item in value)
    else:
        values = (item.strip() for item in re.split(r"[;|]", str(value)))
    return tuple(sorted({item for item in values if item}))


def _namespace(identifier: str) -> str:
    return identifier.partition(":")[0]


def _resolve_by_namespace(
    path: Path,
    external_ids: Iterable[str],
) -> dict[str, XrefResolution]:
    """Keep merge detection within a source namespace, not across aliases."""

    external_ids = tuple(external_ids)
    grouped: dict[str, set[str]] = defaultdict(set)
    for identifier in external_ids:
        if re.fullmatch(r"MNX[RM]\d+", identifier):
            continue
        grouped[_namespace(identifier)].add(identifier)
    resolved: dict[str, XrefResolution] = {
        identifier: XrefResolution(
            external_id=identifier,
            candidate_mnx_ids=(identifier,),
            status="one_to_one",
            mnx_id=identifier,
        )
        for identifier in external_ids
        if re.fullmatch(r"MNX[RM]\d+", identifier)
    }
    for namespace in sorted(grouped):
        resolved.update(resolve_exact_xrefs(path, grouped[namespace]))
    return resolved


def _template_index(
    rows: Iterable[Mapping[str, str]],
) -> dict[tuple[str, str], Mapping[str, str]]:
    result: dict[tuple[str, str], Mapping[str, str]] = {}
    for row in rows:
        key = (row.get("template_model", ""), row.get("template_reaction_id", ""))
        if key in result:
            raise ValueError(f"Duplicate template source reaction: {key}")
        result[key] = row
    return result


def _reaction_external_ids(
    reaction: object,
    template: Mapping[str, str] | None,
) -> tuple[str, ...]:
    identifiers: set[str] = set()
    # Reference source IDs are identifier candidates, not reaction names.
    source_model = str(reaction.annotation.get("hx308.union_source_model", ""))
    if source_model in {"iCS1079", "iCY1170_DHA", "iVS1191"}:
        for identifier in _split_identifiers(
            reaction.annotation.get("hx308.union_source_reaction_id", "")
        ):
            identifiers.add(f"bigg.reaction:{identifier}")
    for identifier in _split_identifiers(reaction.annotation.get("bigg.reaction")):
        identifiers.add(f"bigg.reaction:{identifier}")
    for identifier in _split_identifiers(reaction.annotation.get("kegg.reaction")):
        identifiers.add(f"kegg.reaction:{identifier}")
    if template is not None:
        for identifier in _split_identifiers(template.get("bigg_reaction_ids")):
            identifiers.add(f"bigg.reaction:{identifier}")
        for identifier in _split_identifiers(template.get("kegg_reaction_ids")):
            identifiers.add(f"kegg.reaction:{identifier}")
        for identifier in _split_identifiers(template.get("metanetx_reaction_ids")):
            if re.fullmatch(r"MNXR\d+", identifier):
                identifiers.add(identifier)
    return tuple(sorted(identifiers))


def _compound_external_id(identifier: str) -> str:
    if _KEGG_COMPOUND.fullmatch(identifier):
        return f"kegg.compound:{identifier}"
    if _MNX_COMPOUND.fullmatch(identifier):
        return identifier
    if identifier == "BIOMASS":
        return "BIOMASS"
    return f"bigg.metabolite:{identifier}"


def _terms_from_template(
    template: Mapping[str, str] | None,
) -> tuple[tuple[StoichiometricTerm, ...] | None, str]:
    if template is None or not template.get("chemistry_signature", "").strip():
        return None, "template_chemistry_signature_missing"
    try:
        parsed = parse_template_chemistry_signature(template["chemistry_signature"])
    except ValueError:
        return None, "template_chemistry_signature_invalid"
    if not parsed:
        return None, "template_chemistry_signature_empty"
    return tuple(StoichiometricTerm(
        coefficient=term.coefficient,
        compound_id=_compound_external_id(term.compound_id),
        compartment=term.compartment,
    ) for term in parsed), "template_chemistry_signature"


def _one_annotation_id(annotation: Mapping[str, object], key: str) -> str | None:
    values = _split_identifiers(annotation.get(key))
    return values[0] if len(values) == 1 else None


def _terms_from_model(
    reaction: object,
) -> tuple[tuple[StoichiometricTerm, ...] | None, str]:
    terms: list[StoichiometricTerm] = []
    for metabolite, coefficient in reaction.metabolites.items():
        exact: str | None = None
        kegg = _one_annotation_id(metabolite.annotation, "kegg.compound")
        bigg = _one_annotation_id(metabolite.annotation, "bigg.metabolite")
        mnx = _one_annotation_id(metabolite.annotation, "metanetx.chemical")
        if kegg:
            exact = f"kegg.compound:{kegg}"
        elif bigg:
            exact = f"bigg.metabolite:{bigg}"
        elif mnx:
            exact = f"mnx:{mnx}"
        if exact is None:
            return None, f"model_metabolite_exact_xref_missing:{metabolite.id}"
        terms.append(StoichiometricTerm(
            coefficient=coefficient,
            compound_id=exact,
            compartment=str(metabolite.compartment or ""),
        ))
    return tuple(terms), "model_metabolite_exact_xrefs"


def _detail(resolutions: Iterable[XrefResolution]) -> str:
    return ";".join(
        f"{item.external_id}={item.status}:{','.join(item.candidate_mnx_ids)}"
        for item in sorted(resolutions, key=lambda value: value.external_id)
    )


def _bool(value: bool | None) -> str:
    return "not_tested" if value is None else str(value).lower()


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def audit_mnxref_candidates(
    *,
    model_path: Path,
    template_ledger_path: Path,
    chem_xref_path: Path,
    chem_prop_path: Path,
    reac_xref_path: Path,
    reac_prop_path: Path,
) -> tuple[list[dict[str, str]], dict[str, object]]:
    """Return one MNXref evidence row per simulation-disabled reaction."""

    model = read_sbml_model(str(model_path))
    disabled = sorted((
        reaction for reaction in model.reactions
        if str(reaction.annotation.get("hx308.simulation_active", "true")).lower()
        == "false"
    ), key=lambda reaction: reaction.id)
    templates = _template_index(read_tsv(template_ledger_path))

    prepared: list[dict[str, object]] = []
    all_reaction_external_ids: set[str] = set()
    all_compound_external_ids: set[str] = set()
    for reaction in disabled:
        source_model = str(reaction.annotation.get("hx308.union_source_model", ""))
        source_id = str(reaction.annotation.get(
            "hx308.union_source_reaction_id", reaction.id
        ))
        template = templates.get((source_model, source_id))
        reaction_ids = _reaction_external_ids(reaction, template)
        terms, term_source = _terms_from_template(template)
        if terms is None:
            terms, model_term_source = _terms_from_model(reaction)
            term_source = f"{term_source};{model_term_source}"
        compound_ids = tuple(sorted({
            term.compound_id for term in terms or ()
        }))
        all_reaction_external_ids.update(reaction_ids)
        all_compound_external_ids.update(compound_ids)
        prepared.append({
            "reaction": reaction,
            "source_model": source_model,
            "source_id": source_id,
            "template": template,
            "reaction_ids": reaction_ids,
            "terms": terms,
            "term_source": term_source,
            "compound_ids": compound_ids,
        })

    reaction_xrefs = _resolve_by_namespace(
        reac_xref_path, all_reaction_external_ids
    )
    chemical_xrefs = _resolve_by_namespace(
        chem_xref_path, all_compound_external_ids
    )
    reaction_mnx_ids = {
        mnx_id for item in reaction_xrefs.values()
        for mnx_id in item.candidate_mnx_ids
    }
    chemical_mnx_ids = {
        mnx_id for item in chemical_xrefs.values()
        for mnx_id in item.candidate_mnx_ids
    }
    resources = MnxrefResources(
        reaction_xrefs=reaction_xrefs,
        chemical_xrefs=chemical_xrefs,
        reactions=load_reaction_properties(reac_prop_path, reaction_mnx_ids),
        chemicals=load_chemical_properties(chem_prop_path, chemical_mnx_ids),
    )

    rows: list[dict[str, str]] = []
    reaction_xref_statuses: Counter[str] = Counter()
    compound_xref_statuses: Counter[str] = Counter()
    for item in prepared:
        reaction = item["reaction"]
        template = item["template"]
        reaction_ids = item["reaction_ids"]
        terms = item["terms"]
        reaction_resolutions = tuple(
            reaction_xrefs[identifier] for identifier in reaction_ids
        )
        reaction_xref_statuses.update(
            resolution.status for resolution in reaction_resolutions
        )
        exact_reaction_resolutions = tuple(
            resolution for resolution in reaction_resolutions
            if resolution.is_one_to_one
        )
        reaction_targets = {
            resolution.mnx_id for resolution in exact_reaction_resolutions
        }
        compound_resolutions = tuple(
            chemical_xrefs[identifier] for identifier in item["compound_ids"]
        )
        compound_xref_statuses.update(
            resolution.status for resolution in compound_resolutions
        )

        evidence = None
        if not reaction_ids:
            state = "reaction_exact_identifier_missing"
        elif not exact_reaction_resolutions:
            state = "reaction_xref_unresolved_or_ambiguous"
        elif len(reaction_targets) != 1:
            state = "reaction_xref_conflicting_mnx_targets"
        elif terms is None:
            state = str(item["term_source"])
        elif any(not resolution.is_one_to_one for resolution in compound_resolutions):
            state = "compound_xref_unresolved_or_ambiguous"
        else:
            compound_target_sources: dict[str, set[str]] = defaultdict(set)
            for resolution in compound_resolutions:
                assert resolution.mnx_id is not None
                compound_target_sources[resolution.mnx_id].add(resolution.external_id)
            if any(len(values) > 1 for values in compound_target_sources.values()):
                state = "compound_xref_merge_within_equation"
            else:
                selected = sorted(
                    exact_reaction_resolutions,
                    key=lambda resolution: resolution.external_id,
                )[0]
                evidence = crosscheck_reaction(
                    resources, selected.external_id, terms
                )
                state = evidence.state

        mnx_reaction_id = ""
        equation_match = balanced = transport = "not_tested"
        if evidence is not None:
            mnx_reaction_id = evidence.mnx_reaction_id or ""
            equation_match = _bool(evidence.equation_match)
            balanced = _bool(evidence.balanced)
            transport = _bool(evidence.transport)
        elif len(reaction_targets) == 1:
            mnx_reaction_id = next(iter(reaction_targets)) or ""
            prop = resources.reactions.get(mnx_reaction_id)
            if prop is not None:
                balanced = _bool(prop.balanced)
                transport = _bool(prop.transport)

        rows.append({
            "model_reaction_id": reaction.id,
            "source_model": str(item["source_model"]),
            "source_reaction_id": str(item["source_id"]),
            "reaction_cluster_id": str(reaction.annotation.get(
                "hx308.union_cluster_id", ""
            )),
            "template_reaction_id": template.get("template_reaction_id", "")
            if template else "",
            "template_chemistry_signature": template.get("chemistry_signature", "")
            if template else "",
            "reaction_external_ids": ";".join(reaction_ids),
            "reaction_xref": _detail(reaction_resolutions),
            "mnx_reaction_id": mnx_reaction_id,
            "compound_external_ids": ";".join(item["compound_ids"]),
            "compound_xref": _detail(compound_resolutions),
            "mnx_compound_ids": ";".join(sorted({
                resolution.mnx_id for resolution in compound_resolutions
                if resolution.mnx_id is not None
            })),
            "equation_match": equation_match,
            "balanced": balanced,
            "transport": transport,
            "direction_supported": "false",
            "state": state,
        })

    summary: dict[str, object] = {
        "mnxref_release": "4.5",
        "counts": {
            "disabled_model_reactions": len(disabled),
            "output_rows": len(rows),
            "exact_undirected_equation_matches": sum(
                row["equation_match"] == "true" for row in rows
            ),
            "balanced_mnxref_records": sum(
                row["balanced"] == "true" for row in rows
            ),
            "transport_mnxref_records": sum(
                row["transport"] == "true" for row in rows
            ),
        },
        "state_counts": dict(sorted(Counter(row["state"] for row in rows).items())),
        "reaction_xref_status_counts": dict(sorted(reaction_xref_statuses.items())),
        "compound_xref_status_counts": dict(sorted(compound_xref_statuses.items())),
        "equation_match_counts": dict(sorted(Counter(
            row["equation_match"] for row in rows
        ).items())),
        "policy": {
            "exact_identifiers_only": True,
            "name_join_used": False,
            "mnxref_equations_undirected": True,
            "direction_supported": False,
            "mnxref_direction_used_for_bounds": False,
            "model_mutated": False,
        },
        "input_sha256": {
            str(path): _sha256(path) for path in (
                model_path, template_ledger_path, chem_xref_path, chem_prop_path,
                reac_xref_path, reac_prop_path,
            )
        },
    }
    if len(rows) != len(disabled):
        raise AssertionError("MNXref audit did not emit exactly one row per disabled reaction")
    if any(row["direction_supported"] != "false" for row in rows):
        raise AssertionError("MNXref audit must never claim direction support")
    return rows, summary


def write_outputs(
    rows: Iterable[Mapping[str, str]],
    summary: Mapping[str, object],
    output_path: Path,
    summary_path: Path,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model", type=Path,
        default=ROOT / "models/hx308/stage1/iHX308-GENRE-v0.1-full-reconstruction.xml",
    )
    parser.add_argument(
        "--template-ledger", type=Path,
        default=ROOT / "data/processed/hx308/gpr/multimodel/reaction_template_ledger.tsv",
    )
    parser.add_argument(
        "--mnxref-root", type=Path,
        default=ROOT / "data/external/hx308/chemistry-repair-resources/metanetx/4.5",
    )
    parser.add_argument(
        "--output", type=Path,
        default=ROOT / "reports/hx308-stage1-chemistry-repair/mnxref_repair_candidates.tsv",
    )
    parser.add_argument(
        "--summary", type=Path,
        default=ROOT / "reports/hx308-stage1-chemistry-repair/mnxref_repair_summary.json",
    )
    args = parser.parse_args()
    rows, summary = audit_mnxref_candidates(
        model_path=args.model,
        template_ledger_path=args.template_ledger,
        chem_xref_path=args.mnxref_root / "chem_xref.tsv",
        chem_prop_path=args.mnxref_root / "chem_prop.tsv",
        reac_xref_path=args.mnxref_root / "reac_xref.tsv",
        reac_prop_path=args.mnxref_root / "reac_prop.tsv",
    )
    write_outputs(rows, summary, args.output, args.summary)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
