"""Conservative, auditable growth-medium interfaces for HX-308 smoke tests."""

from __future__ import annotations

import csv
import json
from pathlib import Path


MEDIA_FIELDS = (
    "medium_id", "exchange_reaction_id", "lower_bound", "upper_bound", "mapping_status",
    "component_class", "source", "notes",
)

AMINO_ACID_EXCHANGES = tuple(
    f"EX_{name}_e" for name in (
        "ala", "arg", "asn", "asp", "cys", "gln", "glu", "gly", "his", "ile",
        "leu", "lys", "met", "phe", "pro", "ser", "thr", "trp", "tyr", "val",
    )
)
VITAMIN_EXCHANGES = (
    "EX_thm_e", "EX_vb6_e", "EX_cyancob_e", "EX_bt_e", "EX_vb2_e", "EX_pant_e",
    "EX_fot_e",
)
SEED_DIRECT_CORE = {
    "EX_dglc_e", "EX_nh3_e", "EX_pi_e", "EX_slf_e", "EX_na_e", "EX_k_e",
    "EX_mg_e", "EX_cl_e", "EX_fe2_e", "EX_zn_e", "EX_cu_e",
}
PHYSICAL_SUPPORT = {
    "EX_h2o_e": (-1000.0, "water/proton balancing; finite conventional cap"),
    "EX_h_e": (-1000.0, "water/proton balancing; finite conventional cap"),
    "EX_o2_e": (-20.0, "aerobic connectivity-smoke cap; not measured OUR"),
}
GENERIC_DEFINED_CORE = {
    "EX_dglc_e": (-10.0, "carbon cap shared across media; not derived from g/L"),
    "EX_nh3_e": (-2.0, "inorganic nitrogen budget; chemical-class proxy"),
    "EX_pi_e": (-1.0, "phosphorus budget; chemical-class proxy"),
    "EX_slf_e": (-1.0, "sulfur budget; chemical-class proxy"),
    "EX_na_e": (-2.0, "major-ion availability cap"),
    "EX_k_e": (-1.0, "major-ion availability cap"),
    "EX_mg_e": (-0.5, "major-ion availability cap"),
    "EX_cl_e": (-2.0, "major-ion availability cap"),
    "EX_ca_e": (-0.1, "minor-ion availability cap"),
    "EX_fe2_e": (-0.001, "trace-ion availability cap"),
    "EX_zn_e": (-0.001, "trace-ion availability cap"),
    "EX_cu_e": (-0.001, "trace-ion availability cap"),
}

MEDIUM_SOURCE = {
    "HX308_seed_v2": "config/hx308_media_final_composition.tsv",
    "HX308_GPYS_GLC50": "config/hx308_media_recipes.tsv",
    "HX308_SD_GLC40": "config/hx308_media_recipes.tsv",
    "HX308_YPD_GLC20": "config/hx308_media_recipes.tsv",
}


def _format_bound(value: float) -> str:
    return f"{value:g}"


def _add(
    bounds: dict[str, dict[str, object]], reaction_id: str, lower: float,
    component_class: str, note: str,
) -> None:
    current = bounds.get(reaction_id)
    if current is None or lower < float(current["lower"]):
        bounds[reaction_id] = {
            "lower": lower, "component_class": component_class, "notes": [note],
        }
    else:
        current["notes"].append(note)  # type: ignore[union-attr]


def medium_rows(medium_id: str) -> list[dict[str, str]]:
    """Create a finite interface; bounds are smoke-test assumptions, never concentration conversion."""
    if medium_id not in MEDIUM_SOURCE:
        raise ValueError(f"Unknown HX-308 medium: {medium_id}")
    bounds: dict[str, dict[str, object]] = {}
    for reaction_id, (lower, note) in PHYSICAL_SUPPORT.items():
        _add(bounds, reaction_id, lower, "physical_support", note)

    if medium_id == "HX308_SD_GLC40":
        for reaction_id, (lower, note) in GENERIC_DEFINED_CORE.items():
            _add(bounds, reaction_id, lower, "ynb_defined_core_proxy", note)
        for reaction_id in VITAMIN_EXCHANGES:
            _add(
                bounds, reaction_id, -0.001, "ynb_defined_core_proxy",
                "generic YNB-class vitamin availability; manufacturer/catalog unknown",
            )
        medium_note = (
            "SD is a defined-core connectivity proxy, not a reconstruction of a specific 6.7 g/L "
            "YNB product; amino-acid supplementation and ammonium formulation remain unknown"
        )
    elif medium_id == "HX308_seed_v2":
        for reaction_id, (lower, note) in GENERIC_DEFINED_CORE.items():
            component_class = (
                "seed_defined_component" if reaction_id in SEED_DIRECT_CORE
                else "yeast_extract_inorganic_proxy"
            )
            _add(bounds, reaction_id, lower, component_class, note)
        _add(bounds, "EX_glu_e", -2.0, "seed_defined_component", "monosodium glutamate carbon/nitrogen cap")
        for reaction_id in AMINO_ACID_EXCHANGES:
            _add(
                bounds, reaction_id, -0.02, "yeast_extract_proxy",
                "4 g/L yeast extract proxy; 20-amino-acid aggregate cap <=0.4",
            )
        for reaction_id in VITAMIN_EXCHANGES:
            explicit = reaction_id in {"EX_thm_e", "EX_vb6_e", "EX_cyancob_e"}
            _add(
                bounds, reaction_id, -0.001 if explicit else -0.0001,
                "seed_defined_vitamin" if explicit else "yeast_extract_proxy",
                "B1/B6/B12 form proxy at confirmed 1 mg/L" if explicit else "minor yeast-extract vitamin proxy",
            )
        medium_note = (
            "main salts/glucose/MSG are presence-mapped; yeast extract is bounded; vitamin forms are "
            "proxies; hydrate-ambiguous and absent trace exchanges are audited separately"
        )
    else:
        core = dict(GENERIC_DEFINED_CORE)
        core["EX_nh3_e"] = (-1.0, "complex-nutrient inorganic-N proxy budget")
        if medium_id == "HX308_GPYS_GLC50":
            core.update({
                "EX_na_e": (-5.0, "sea-salt major-ion proxy"),
                "EX_cl_e": (-5.0, "sea-salt major-ion proxy"),
                "EX_k_e": (-1.0, "sea-salt major-ion proxy"),
                "EX_mg_e": (-1.0, "sea-salt major-ion proxy"),
            })
        for reaction_id, (lower, note) in core.items():
            _add(bounds, reaction_id, lower, "complex_medium_core_proxy", note)
        for reaction_id in AMINO_ACID_EXCHANGES:
            _add(
                bounds, reaction_id, -0.05, "complex_peptide_amino_acid_proxy",
                "tryptone/peptone/yeast-extract proxy; 20-amino-acid aggregate cap <=1.0",
            )
        for reaction_id in VITAMIN_EXCHANGES:
            _add(
                bounds, reaction_id, -0.001, "complex_vitamin_proxy",
                "yeast-extract vitamin proxy; no manufacturer composition assumed",
            )
        medium_note = (
            "complex ingredients represented by bounded standard amino-acid, vitamin and inorganic-N "
            "budgets; this is not an exact tryptone/peptone/yeast-extract composition"
        )

    rows = []
    for reaction_id in sorted(bounds):
        entry = bounds[reaction_id]
        notes = list(entry["notes"])
        notes.append(medium_note)
        notes.append("flux unit mmol/gDW/h; experimental g/L remains in the cited recipe table")
        rows.append({
            "medium_id": medium_id,
            "exchange_reaction_id": reaction_id,
            "lower_bound": _format_bound(float(entry["lower"])),
            "upper_bound": "1000",
            "mapping_status": "ready",
            "component_class": str(entry["component_class"]),
            "source": MEDIUM_SOURCE[medium_id],
            "notes": "; ".join(notes),
        })
    return rows


def all_medium_rows() -> list[dict[str, str]]:
    return [row for medium_id in MEDIUM_SOURCE for row in medium_rows(medium_id)]


def encode_exchange_bounds(rows: list[dict[str, str]]) -> str:
    return ";".join(
        f"{row['exchange_reaction_id']}={row['lower_bound']},{row['upper_bound']}"
        for row in sorted(rows, key=lambda item: item["exchange_reaction_id"])
    )


def audit_exchange_models(reference: object, draft: object) -> tuple[list[dict[str, str]], dict[str, object]]:
    """Inventory every reference exchange and its boundary metabolite in both models."""
    draft_by_id = {reaction.id: reaction for reaction in draft.exchanges}
    rows: list[dict[str, str]] = []
    for reaction in sorted(reference.exchanges, key=lambda item: item.id):
        metabolites = list(reaction.metabolites)
        metabolite = metabolites[0] if len(metabolites) == 1 else None
        draft_reaction = draft_by_id.get(reaction.id)
        draft_metabolites = list(draft_reaction.metabolites) if draft_reaction is not None else []
        draft_metabolite = draft_metabolites[0] if len(draft_metabolites) == 1 else None
        rows.append({
            "exchange_reaction_id": reaction.id,
            "exchange_name": reaction.name,
            "ivs_boundary_metabolite_id": "" if metabolite is None else metabolite.id,
            "ivs_boundary_metabolite_name": "" if metabolite is None else metabolite.name,
            "ivs_formula": "" if metabolite is None else str(metabolite.formula or ""),
            "ivs_charge": "" if metabolite is None or metabolite.charge is None else str(metabolite.charge),
            "ivs_stoichiometric_coefficient": "" if metabolite is None else str(reaction.metabolites[metabolite]),
            "ivs_lower_bound": str(reaction.lower_bound),
            "ivs_upper_bound": str(reaction.upper_bound),
            "draft_exchange_present": "true" if draft_reaction is not None else "false",
            "draft_boundary_metabolite_id": "" if draft_metabolite is None else draft_metabolite.id,
            "draft_metabolite_id_matches": (
                "true" if metabolite is not None and draft_metabolite is not None
                and metabolite.id == draft_metabolite.id else "false"
            ),
            "draft_stoichiometric_coefficient": (
                "" if draft_metabolite is None else str(draft_reaction.metabolites[draft_metabolite])
            ),
            "draft_lower_bound": "" if draft_reaction is None else str(draft_reaction.lower_bound),
            "draft_upper_bound": "" if draft_reaction is None else str(draft_reaction.upper_bound),
        })
    mapped = {row["exchange_reaction_id"] for row in all_medium_rows()}
    reference_ids = {reaction.id for reaction in reference.exchanges}
    draft_ids = set(draft_by_id)
    summary = {
        "ivs_exchange_count": len(reference_ids),
        "draft_exchange_count": len(draft_ids),
        "exchange_id_sets_identical": reference_ids == draft_ids,
        "ivs_single_metabolite_exchange_count": sum(len(r.metabolites) == 1 for r in reference.exchanges),
        "mapped_medium_exchange_count": len(mapped),
        "mapped_exchanges_missing_from_ivs": sorted(mapped - reference_ids),
        "mapped_exchanges_missing_from_draft": sorted(mapped - draft_ids),
        "seed_unresolved_components": [
            "MnCl2: hydrate unspecified and no manganese exchange",
            "CoCl2: hydrate unspecified and no cobalt exchange",
            "NiSO4: hydrate unspecified and no nickel exchange",
            "Na2MoO4?: exact written identity unresolved; EX_Mo_e exists but is intentionally not enabled",
            "concentrated H2SO4: not a nutrient exchange",
        ],
        "interpretation": (
            "Bounds are finite connectivity-smoke assumptions in mmol/gDW/h. Recipe concentrations "
            "remain separate and were not converted to uptake fluxes."
        ),
    }
    return rows, summary


def seed_uncertainty_rows() -> list[dict[str, str]]:
    """List seed-medium ambiguities separately from the runnable presence/proxy interface."""
    records = (
        ("sodium sulfate", "Na2SO4", "actual hydrate form not rechecked", "EX_na_e;EX_slf_e", "presence-only ion mapping; no molar conversion"),
        ("monosodium glutamate", "20 g/L", "hydrate/product purity unknown", "EX_glu_e;EX_na_e", "bounded presence mapping; no molar conversion"),
        ("vitamin B1", "1 mg/L", "salt/form unknown", "EX_thm_e", "thiamin-family proxy"),
        ("vitamin B6", "1 mg/L", "vitamer/form unknown", "EX_vb6_e", "pyridoxine proxy"),
        ("vitamin B12", "1 mg/L", "cobalamin form unknown", "EX_cyancob_e", "cyanocobalamin proxy"),
        ("manganese chloride", "0.008 g/L", "hydrate unknown; no iVS manganese exchange", "", "not mapped"),
        ("zinc sulfate", "0.008 g/L", "hydrate unknown", "EX_zn_e", "presence-only ion mapping; no molar conversion"),
        ("cobalt chloride", "0.0001 g/L", "hydrate unknown; no iVS cobalt exchange", "", "not mapped"),
        ("sodium molybdate candidate", "0.0001 g/L", "written identity and hydrate unresolved", "EX_Mo_e", "exchange exists but intentionally not enabled"),
        ("copper sulfate", "0.006 g/L", "hydrate unknown", "EX_cu_e", "presence-only ion mapping; no molar conversion"),
        ("nickel sulfate", "0.006 g/L", "hydrate unknown; no iVS nickel exchange", "", "not mapped"),
        ("iron(II) sulfate", "0.02 g/L", "hydrate unknown", "EX_fe2_e", "presence-only ion mapping; no molar conversion"),
        ("concentrated sulfuric acid", "0.01 mL/L", "actual concentration/reagent grade unknown", "", "not a nutrient exchange"),
    )
    return [
        {
            "medium_id": "HX308_seed_v2", "component": component,
            "recorded_final_amount": amount, "uncertainty": uncertainty,
            "candidate_exchange_ids": exchanges, "mapping_policy": policy,
        }
        for component, amount, uncertainty, exchanges, policy in records
    ]


def write_tsv(rows: list[dict[str, str]], path: Path, fields: tuple[str, ...] | None = None) -> None:
    fields = fields or tuple(rows[0])
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(payload: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
