"""Compact InterPro evidence and conservative metabolic-candidate helpers.

The full InterProScan TSV contains repeated member-database hits and very large
pathway fields.  Stage 1 uses this module to retain auditable gene-level
evidence without treating a domain match as a reaction assignment.
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable


INTERPRO_FIELDS = (
    "protein_id", "sequence_md5", "protein_length", "analysis", "signature_accession",
    "signature_description", "start", "end", "score", "status", "date",
    "interpro_accession", "interpro_description", "go_terms", "pathways",
)

CATALYTIC_TERMS = (
    "dehydrogenase", "reductase", "oxidase", "oxygenase", "peroxidase",
    "synthase", "synthetase", "transferase", "hydrolase", "lyase", "isomerase",
    "epimerase", "racemase", "carboxylase", "decarboxylase", "deaminase",
    "aminotransferase", "transaminase", "desaturase", "elongase", "thioesterase",
    "lipase", "phospholipase", "esterase", "glycosidase", "glycosyltransferase",
    "phosphorylase", "kinase", "phosphatase", "atpase", "gtpase", "peptidase",
    "protease", "cytochrome p450", "fatty acid synthase", "acyl carrier",
)
TRANSPORT_TERMS = (
    "transporter", "transport protein", "permease", "carrier protein", "solute carrier",
    "antiporter", "symporter", "uniporter", "ion channel", "porin", "translocase",
    "abc-type", "abc transporter", "major facilitator", "drug/metabolite transporter",
)
GENERIC_NONMETABOLIC_TERMS = (
    "protein kinase", "receptor kinase", "histone", "transcription", "translation",
    "ribosomal", "dna repair", "rna polymerase", "ubiquitin", "motor protein",
    "kinesin", "myosin", "dynein", "cell cycle", "apoptosis",
)
ENZYME_WORDS = frozenset(
    term for phrase in CATALYTIC_TERMS for term in phrase.split()
    if term not in {"protein", "acid", "carrier"}
)
STOPWORDS = frozenset({
    "the", "and", "or", "of", "a", "an", "family", "protein", "domain", "like",
    "type", "subunit", "chain", "superfamily", "containing", "putative", "probable",
    "dependent", "binding", "activity", "enzyme", "class", "precursor", "mitochondrial",
})


def _clean(value: str) -> str:
    return "" if value == "-" else value.strip()


def _matches_any(text: str, terms: Iterable[str]) -> bool:
    lowered = text.casefold()
    return any(term in lowered for term in terms)


def classify_description(text: str) -> set[str]:
    """Return discovery classes for a signature description.

    Protein kinases and other regulatory proteins are not called metabolic from
    that phrase alone.  They can still enter the universe through a specific
    KO/EC/reaction or another metabolic description.
    """
    lowered = text.casefold()
    classes: set[str] = set()
    if _matches_any(lowered, TRANSPORT_TERMS):
        classes.add("transport")
    catalytic = _matches_any(lowered, CATALYTIC_TERMS)
    generic_nonmetabolic = _matches_any(lowered, GENERIC_NONMETABOLIC_TERMS)
    if catalytic and not (generic_nonmetabolic and not classes):
        classes.add("catalytic")
    return classes


def compact_interpro_tsv(path: Path, expected_ids: Iterable[str]) -> list[dict[str, str]]:
    """Stream a full InterProScan TSV into one deterministic row per protein."""
    expected = set(expected_ids)
    evidence: dict[str, dict[str, object]] = {
        gene: {
            "protein_length": "", "sequence_md5": "", "analyses": set(),
            "signature_accessions": set(), "interpro_accessions": set(), "go_terms": set(),
            "metacyc_pathways": set(), "catalytic_descriptions": set(),
            "transport_descriptions": set(), "metabolic_analyses": set(), "match_rows": 0,
        }
        for gene in expected
    }
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, values in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(values) > len(INTERPRO_FIELDS):
                raise ValueError(f"InterPro row {line_number} has {len(values)} fields")
            values.extend([""] * (len(INTERPRO_FIELDS) - len(values)))
            row = {key: _clean(value) for key, value in zip(INTERPRO_FIELDS, values)}
            gene = row["protein_id"]
            if gene not in evidence:
                raise ValueError(f"Unexpected InterPro protein ID at line {line_number}: {gene}")
            item = evidence[gene]
            item["match_rows"] = int(item["match_rows"]) + 1
            item["protein_length"] = row["protein_length"]
            item["sequence_md5"] = row["sequence_md5"]
            for field, value in (
                ("analyses", row["analysis"]),
                ("signature_accessions", row["signature_accession"]),
                ("interpro_accessions", row["interpro_accession"]),
            ):
                if value:
                    cast_set = item[field]
                    assert isinstance(cast_set, set)
                    cast_set.add(value)
            if row["go_terms"]:
                go_terms = item["go_terms"]
                assert isinstance(go_terms, set)
                go_terms.update(term for term in row["go_terms"].split("|") if term)
            if "MetaCyc:" in row["pathways"]:
                metacyc = item["metacyc_pathways"]
                assert isinstance(metacyc, set)
                metacyc.update(re.findall(r"MetaCyc:[^|]+", row["pathways"]))
            descriptions = " | ".join(
                value for value in (row["signature_description"], row["interpro_description"]) if value
            )
            classes = classify_description(descriptions)
            for class_name in classes:
                desc_set = item[f"{class_name}_descriptions"]
                assert isinstance(desc_set, set)
                desc_set.update(
                    value for value in (row["signature_description"], row["interpro_description"])
                    if value and class_name in classify_description(value)
                )
                analyses = item["metabolic_analyses"]
                assert isinstance(analyses, set)
                analyses.add(row["analysis"])

    rows: list[dict[str, str]] = []
    set_fields = {
        "analyses", "signature_accessions", "interpro_accessions", "go_terms",
        "metacyc_pathways", "catalytic_descriptions", "transport_descriptions",
        "metabolic_analyses",
    }
    for gene in sorted(evidence):
        item = evidence[gene]
        catalytic = item["catalytic_descriptions"]
        transport = item["transport_descriptions"]
        assert isinstance(catalytic, set) and isinstance(transport, set)
        rows.append({
            "gene_id": gene,
            "protein_length": str(item["protein_length"]),
            "sequence_md5": str(item["sequence_md5"]),
            "match_rows": str(item["match_rows"]),
            **{
                field: ";".join(sorted(str(value) for value in item[field]))
                for field in sorted(set_fields)
            },
            "interpro_catalytic_candidate": str(bool(catalytic)).lower(),
            "interpro_transport_candidate": str(bool(transport)).lower(),
            "interpro_discovery_only": str(bool(catalytic or transport)).lower(),
        })
    return rows


def informative_tokens(text: str) -> set[str]:
    return {
        token for token in re.findall(r"[a-z0-9]+", text.casefold())
        if len(token) >= 3 and token not in STOPWORDS
    }


def reaction_domain_match(reaction_name: str, descriptions: Iterable[str]) -> tuple[bool, str]:
    """Conservatively require enzyme-class and substrate/family token agreement."""
    reaction_tokens = informative_tokens(reaction_name)
    for description in descriptions:
        desc_tokens = informative_tokens(description)
        shared = reaction_tokens & desc_tokens
        enzyme_shared = shared & ENZYME_WORDS
        substrate_shared = shared - ENZYME_WORDS
        if enzyme_shared and substrate_shared:
            return True, f"class={','.join(sorted(enzyme_shared))};specific={','.join(sorted(substrate_shared))}"
        # Exact multi-token enzyme names such as adenylosuccinate lyase remain safe.
        if len(shared) >= 3 and (classify_description(reaction_name) & classify_description(description)):
            return True, f"three_token_exact={','.join(sorted(shared))}"
    return False, "no_enzyme_class_plus_specific_token_match"


def classify_metabolic_category(text: str) -> set[str]:
    lowered = text.casefold()
    categories: set[str] = set()
    patterns = {
        "lipid": ("lipid", "fatty acid", "acyl-coa", "sterol", "phospholipid", "triacylglycer", "desatur", "elongase"),
        "carbohydrate": ("glycol", "glucose", "fructose", "mannose", "galactose", "starch", "sugar", "carbohydrate", "pentose"),
        "amino_acid": ("amino acid", "glutamate", "glutamine", "aspartate", "lysine", "leucine", "valine", "serine", "glycine", "histidine", "tryptophan", "tyrosine", "phenylalanine", "arginine", "proline", "methionine", "cysteine", "threonine"),
        "nucleotide": ("purine", "pyrimidine", "nucleotide", "adenyl", "guanyl", "urid", "cytid", "thymid"),
        "cofactor_vitamin": ("cofactor", "vitamin", "folate", "thiamine", "riboflavin", "biotin", "porphyrin", "heme", "nad", "coa"),
        "energy": ("respir", "electron transport", "oxidative phosphorylation", "atp synth", "tca cycle", "citric acid"),
        "transport": TRANSPORT_TERMS,
        "secondary_metabolism": ("secondary metabol", "terpen", "polyketide", "nonribosomal", "carotenoid"),
    }
    for category, terms in patterns.items():
        if _matches_any(lowered, terms):
            categories.add(category)
    return categories or {"other_metabolic"}
