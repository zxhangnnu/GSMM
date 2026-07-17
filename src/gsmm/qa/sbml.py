"""Strict SBML Level 3 FBC and COBRApy round-trip checks."""

from __future__ import annotations

import hashlib
import json
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _check(check_id: str, passed: bool, details: str) -> dict[str, str]:
    return {
        "check_id": check_id,
        "status": "PASS" if passed else "FAIL",
        "details": details,
    }


def _identifier_set(items: Any) -> set[str]:
    return {item.id for item in items}


def _summarize_messages(messages: list[dict[str, object]]) -> list[dict[str, object]]:
    counts = Counter(
        (str(item["severity"]), str(item["category"]), int(item["error_id"]))
        for item in messages
    )
    samples = {}
    for item in messages:
        key = (str(item["severity"]), str(item["category"]), int(item["error_id"]))
        samples.setdefault(key, str(item["message"]))
    return [
        {
            "severity": key[0], "category": key[1], "error_id": key[2],
            "count": count, "sample_message": samples[key],
        }
        for key, count in sorted(counts.items())
    ]


def audit_sbml_fbc_roundtrip(model_path: Path, *, baseline_only: bool = False) -> dict[str, object]:
    """Audit an SBML model with libSBML, COBRApy, and a fresh SBML round trip.

    ``baseline_only`` marks reference-model runs explicitly. It does not relax
    any technical checks and prevents a reference baseline from being mistaken
    for HX-308 acceptance evidence.
    """
    import cobra
    import libsbml

    model_path = model_path.resolve()
    document = libsbml.readSBMLFromFile(str(model_path))
    document.checkConsistency()
    errors = []
    warnings = []
    for index in range(document.getNumErrors()):
        error = document.getError(index)
        row = {
            "severity": error.getSeverityAsString(),
            "category": error.getCategoryAsString(),
            "error_id": error.getErrorId(),
            "message": error.getMessage().strip(),
        }
        if error.getSeverity() >= libsbml.LIBSBML_SEV_ERROR:
            errors.append(row)
        else:
            warnings.append(row)

    sbml_model = document.getModel()
    fbc_enabled = bool(document.isPackageEnabled("fbc"))
    checks = [
        _check("libsbml_model_present", sbml_model is not None, "libSBML parsed an SBML model"),
        _check(
            "sbml_level_3",
            document.getLevel() == 3,
            f"observed level={document.getLevel()}, version={document.getVersion()}",
        ),
        _check("fbc_package_enabled", fbc_enabled, "SBML FBC package is enabled"),
        _check("libsbml_no_error_or_fatal", not errors, f"error_or_fatal_count={len(errors)}"),
    ]
    if sbml_model is None:
        return {
            "model_path": model_path.as_posix(),
            "model_sha256": sha256_file(model_path),
            "baseline_only": baseline_only,
            "status": "FAIL",
            "checks": checks,
            "libsbml_error_count": len(errors),
            "libsbml_warning_count": len(warnings),
            "libsbml_errors": _summarize_messages(errors),
            "libsbml_warnings": _summarize_messages(warnings),
        }

    model = cobra.io.read_sbml_model(str(model_path))
    original_ids = {
        "reactions": _identifier_set(model.reactions),
        "metabolites": _identifier_set(model.metabolites),
        "genes": _identifier_set(model.genes),
    }
    empty_ids = {
        kind: sorted(identifier for identifier in identifiers if not identifier)
        for kind, identifiers in original_ids.items()
    }
    missing_rule_genes: dict[str, list[str]] = {}
    declared_genes = original_ids["genes"]
    original_rules = {}
    for reaction in model.reactions:
        rule_genes = {gene.id for gene in reaction.genes}
        missing = sorted(rule_genes - declared_genes)
        if missing:
            missing_rule_genes[reaction.id] = missing
        original_rules[reaction.id] = str(reaction.gpr)

    with tempfile.TemporaryDirectory(prefix="hx308-sbml-roundtrip-") as directory:
        roundtrip_path = Path(directory) / "roundtrip.xml"
        cobra.io.write_sbml_model(model, str(roundtrip_path))
        roundtrip_document = libsbml.readSBMLFromFile(str(roundtrip_path))
        roundtrip_model = cobra.io.read_sbml_model(str(roundtrip_path))
        roundtrip_ids = {
            "reactions": _identifier_set(roundtrip_model.reactions),
            "metabolites": _identifier_set(roundtrip_model.metabolites),
            "genes": _identifier_set(roundtrip_model.genes),
        }
        roundtrip_rules = {
            reaction.id: str(reaction.gpr) for reaction in roundtrip_model.reactions
        }
        roundtrip_fbc = bool(roundtrip_document.isPackageEnabled("fbc"))

    changed_ids = {
        kind: {
            "lost": sorted(original_ids[kind] - roundtrip_ids[kind]),
            "gained": sorted(roundtrip_ids[kind] - original_ids[kind]),
        }
        for kind in original_ids
        if original_ids[kind] != roundtrip_ids[kind]
    }
    changed_rules = sorted(
        reaction_id
        for reaction_id, rule in original_rules.items()
        if roundtrip_rules.get(reaction_id) != rule
    )
    checks.extend([
        _check(
            "component_ids_nonempty_unique",
            not any(empty_ids.values())
            and len(model.reactions) == len(original_ids["reactions"])
            and len(model.metabolites) == len(original_ids["metabolites"])
            and len(model.genes) == len(original_ids["genes"]),
            "reaction/metabolite/gene IDs are non-empty and unique",
        ),
        _check(
            "gpr_genes_declared",
            not missing_rule_genes,
            f"reactions_with_missing_gene_ids={len(missing_rule_genes)}",
        ),
        _check("roundtrip_fbc_enabled", roundtrip_fbc, "COBRApy output retains FBC"),
        _check("roundtrip_component_ids_stable", not changed_ids, f"changed_groups={list(changed_ids)}"),
        _check("roundtrip_gpr_stable", not changed_rules, f"changed_rule_count={len(changed_rules)}"),
    ])
    result = {
        "model_path": model_path.as_posix(),
        "model_sha256": sha256_file(model_path),
        "baseline_only": baseline_only,
        "tool_versions": {
            "cobra": cobra.__version__,
            "libsbml": libsbml.getLibSBMLDottedVersion(),
        },
        "sbml_level": document.getLevel(),
        "sbml_version": document.getVersion(),
        "fbc_enabled": fbc_enabled,
        "counts": {kind: len(ids) for kind, ids in original_ids.items()},
        "status": "PASS" if all(item["status"] == "PASS" for item in checks) else "FAIL",
        "checks": checks,
        "missing_gpr_gene_ids": missing_rule_genes,
        "roundtrip_changed_ids": changed_ids,
        "roundtrip_changed_gprs": changed_rules,
        "libsbml_error_count": len(errors),
        "libsbml_warning_count": len(warnings),
        "libsbml_errors": _summarize_messages(errors),
        "libsbml_warnings": _summarize_messages(warnings),
    }
    return result


def write_json(payload: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
