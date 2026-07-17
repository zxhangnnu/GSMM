"""Parsers and conservative classifiers for reaction/transport resources.

Database direction fields are retained as provenance-bearing priors.  They are
never interpreted here as condition-specific thermodynamic bounds.
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


def load_rhea_records(path: Path) -> dict[str, dict[str, str]]:
    records: dict[str, dict[str, str]] = {}
    current: dict[str, str] = {}
    with _open_text(path) as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line == "///":
                if "ENTRY" in current:
                    records[current["ENTRY"].removeprefix("RHEA:")] = current
                current = {}
                continue
            if not line.strip():
                continue
            key = line[:12].strip()
            value = line[12:].strip()
            if key:
                current[key] = value
            elif current:
                last = next(reversed(current))
                current[last] = f"{current[last]} {value}".strip()
    return records


def load_rhea_xrefs(path: Path) -> dict[str, list[dict[str, str]]]:
    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            index[row["ID"]].append(row)
    return dict(index)


def _aliases(value: str, namespace: str) -> set[str]:
    match = re.search(rf"(?:^|\|){re.escape(namespace)}:\s*([^|]+)", value or "", flags=re.I)
    if not match:
        return set()
    return {item.strip() for item in match.group(1).split(";") if item.strip()}


def load_modelseed_reactions(paths: Iterable[Path]) -> dict[str, dict[str, list[dict[str, str]]]]:
    indexes: dict[str, dict[str, list[dict[str, str]]]] = {
        "KEGG": defaultdict(list),
        "Rhea": defaultdict(list),
        "EC": defaultdict(list),
    }
    for path in paths:
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                for namespace in ("KEGG", "Rhea"):
                    for identifier in _aliases(row.get("aliases", ""), namespace):
                        indexes[namespace][identifier].append(row)
                for ec in re.split(r"[;|,\s]+", row.get("ec_numbers", "") or ""):
                    if re.fullmatch(r"\d+(?:\.\d+){1,3}(?:\.-)?", ec):
                        indexes["EC"][ec].append(row)
    return {namespace: dict(values) for namespace, values in indexes.items()}


def load_tcdb_records(path: Path) -> dict[str, list[dict[str, str]]]:
    records: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            match = re.match(r"gnl\|TC-DB\|([^|]+)\|([^\s]+)\s*(.*)", header)
            if not match:
                continue
            accession, tcid, description = match.groups()
            records[accession].append({"accession": accession, "tcid": tcid, "description": description})
    return dict(records)


def classify_tc_mechanism(tcid: str) -> tuple[str, str]:
    top = (tcid or "").split(".", 1)[0]
    mapping = {
        "1": ("channel_or_pore", "B"),
        "2": ("secondary_carrier", "B"),
        "3": ("primary_active_transporter", "B"),
        "4": ("group_translocator", "B"),
        "5": ("transmembrane_electron_carrier", "B"),
        "8": ("accessory_transport_factor", "C"),
        "9": ("incompletely_characterized_transport", "C"),
    }
    return mapping.get(top, ("unresolved_transport_mechanism", "C"))


LIPID_RULES: tuple[tuple[str, str, str], ...] = (
    ("pufa_synthase_pks", r"polyunsaturated fatty acid synthase subunit|\bORF[- ]?[ABC]\b", "overall_complex_and_module_evidence"),
    ("type_i_fas", r"fatty acid synthase|animal-type fatty acid synthase|\bKOG1202\b", "iterative_module_candidate"),
    ("elongase_desaturase", r"elongase|desaturase|\bELOVL\b|omega-[36] fatty acid", "discrete_reaction_candidate"),
    ("tag_phospholipid_synthesis", r"triacylglycerol|diacylglycerol acyltransferase|glycerol-3-phosphate acyltransferase|lysophosphatidate acyltransferase|phosphatidate phosphatase|phosphatidyl(?:choline|ethanolamine|serine|inositol)|choline-phosphate cytidylyltransferase", "discrete_reaction_candidate"),
    ("lipolysis", r"(?:triacylglycerol |diacylglycerol |monoacylglycerol |phospho)?lipase|phospholipase|lysophospholipase", "discrete_reaction_candidate"),
    ("beta_oxidation", r"beta[- ]oxid|β[- ]oxid|acyl-CoA oxidase|enoyl-CoA hydratase|3-hydroxyacyl-CoA dehydrogenase|3-ketoacyl-CoA thiolase|carnitine[-/]acylcarnitine", "compartment_specific_cycle_candidate"),
)


def classify_lipid_pathways(text: str) -> list[dict[str, str]]:
    found: list[dict[str, str]] = []
    is_pufa_complex = bool(re.search(LIPID_RULES[0][1], text or "", flags=re.I))
    for category, pattern, representation in LIPID_RULES:
        if category == "type_i_fas" and is_pufa_complex:
            continue
        if re.search(pattern, text or "", flags=re.I):
            compartment = "peroxisome" if re.search(r"peroxisom", text, re.I) else "mitochondrion" if re.search(r"mitochond", text, re.I) else "unresolved"
            found.append({"category": category, "representation": representation, "compartment_hint": compartment})
    return found
