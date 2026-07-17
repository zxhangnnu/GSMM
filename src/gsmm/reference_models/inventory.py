"""Dependency-free structural inventory for SBML reference models."""

from __future__ import annotations

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path


GENE_RULE_PATTERN = re.compile(r"GENE(?:_| )ASSOCIATION:\s*([^<\n]+)", re.I)
GENE_TOKEN_PATTERN = re.compile(r"\b(?:Aurli1_\d+|[A-Za-z][A-Za-z0-9_.:-]*\d[A-Za-z0-9_.:-]*)\b")
LOGICAL_TOKENS = {"and", "or", "true", "false"}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def count_children(root: ET.Element, list_name: str) -> int:
    for element in root.iter():
        if local_name(element.tag) == list_name:
            return len(list(element))
    return 0


def collect_gene_ids(root: ET.Element, raw_text: str) -> set[str]:
    genes = set()
    for element in root.iter():
        if local_name(element.tag) != "geneProduct":
            continue
        genes.update(
            value for attribute, value in element.attrib.items()
            if local_name(attribute) == "id" and value
        )
    for rule in GENE_RULE_PATTERN.findall(raw_text):
        genes.update(
            token for token in GENE_TOKEN_PATTERN.findall(rule)
            if token.lower() not in LOGICAL_TOKENS
        )
    genes.discard("")
    return genes


def inventory_sbml(path: Path, *, model_id: str, source_url: str, accessed: str) -> dict[str, object]:
    raw_text = path.read_text(encoding="utf-8", errors="replace")
    root = ET.fromstring(raw_text)
    model = next((element for element in root.iter() if local_name(element.tag) == "model"), None)
    return {
        "model_id": model_id,
        "path": path.as_posix(),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
        "source_url": source_url,
        "accessed": accessed,
        "sbml_level": root.attrib.get("level", ""),
        "sbml_version": root.attrib.get("version", ""),
        "encoded_model_id": model.attrib.get("id", "") if model is not None else "",
        "compartments": count_children(root, "listOfCompartments"),
        "metabolites": count_children(root, "listOfSpecies"),
        "reactions": count_children(root, "listOfReactions"),
        "gene_products_or_rule_tokens": len(collect_gene_ids(root, raw_text)),
    }


def write_inventory(inventory: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(inventory, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
