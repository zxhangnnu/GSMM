"""Freeze and quality-audit the iHX308 v0.2 reference-model library.

Raw model artifacts stay under ignored ``data/external`` paths.  The tracked
outputs are a source registry, per-model QC, and a manifest that binds every
usable artifact to its exact content hash and allowed scope.
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import importlib.metadata
import io
import json
import os
import platform
import re
import tempfile
import urllib.request
import warnings
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import libsbml
from cobra.io import load_json_model, read_sbml_model

from .v02_baseline import classify_balance


FREEZE_DATE = "2026-07-17"
NA_VALUES = {"", "NA", "N/A", "na", "null", "None"}
AVAILABLE_PREFIX = "available"

REGISTRY_FIELDS = (
    "reference_id", "model_name", "species", "strain", "reference_tier",
    "source_family", "model_role", "intended_use", "forbidden_transfer",
    "discovered_version", "selected_version", "release_date", "commit",
    "doi", "citation_url", "source_kind", "source_url", "archive_member",
    "license", "license_use_status", "accessed", "availability_status",
    "selection_reason", "notes", "local_path", "file_status", "file_sha256",
    "file_bytes", "archive_local_path", "archive_sha256", "archive_bytes",
    "support_local_path", "support_sha256", "support_bytes",
    "declared_crosswalk_eligible", "expected_disposition",
)

QC_FIELDS = (
    "reference_id", "availability_status", "expected_disposition",
    "actual_disposition", "file_format", "file_identity_status",
    "sbml_parse_status", "sbml_level", "sbml_version", "sbml_error_count",
    "sbml_error_codes", "sbml_error_details_json", "cobra_import_status",
    "reaction_count", "metabolite_count", "gene_count",
    "compartment_count", "compartments", "objective_reaction_count",
    "gpr_reaction_count", "metabolites_with_formula",
    "metabolites_with_charge", "mass_balanced_reactions",
    "mass_unbalanced_reactions", "mass_incomplete_missing_formula_reactions",
    "mass_incomplete_generic_formula_reactions",
    "mass_incomplete_invalid_formula_reactions",
    "mass_not_applicable_reactions", "charge_balanced_reactions",
    "charge_unbalanced_reactions", "charge_incomplete_missing_charge_reactions",
    "charge_not_applicable_reactions", "invalid_bound_reactions",
    "reaction_nonportable_identifier_count",
    "metabolite_nonportable_identifier_count",
    "gene_nonportable_identifier_count", "nonportable_identifier_count",
    "target_modules_present", "module_counts_json",
    "phototrophic_pattern_reactions", "phototrophic_compartment_reactions",
    "phototrophic_exclusion_reactions", "excluded_compartment_ids",
    "excluded_compartment_names", "license_status",
    "applicability_status", "entity_filter_required",
    "entity_filter_reason_codes", "crosswalk_eligible", "qa_status", "qa_notes",
)

ENTITY_EXCLUSION_FIELDS = (
    "reference_id", "entity_type", "entity_id", "exclusion_type",
    "matched_pattern", "excluded_compartments", "reason",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(
    path: Path,
    fieldnames: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def clean(value: str | None) -> str:
    value = (value or "").strip()
    return "" if value in NA_VALUES else value


def single_line(value: object) -> str:
    """Collapse tool diagnostics to a TSV-safe single line."""
    return " ".join(str(value).replace("\r", " ").replace("\n", " ").split())


def as_bool(value: str) -> bool:
    normalized = clean(value).lower()
    if normalized not in {"true", "false"}:
        raise ValueError(f"Expected true/false, observed {value!r}")
    return normalized == "true"


def _verify_file(path: Path, expected_sha: str, expected_bytes: str) -> None:
    if not path.is_file():
        raise FileNotFoundError(path)
    observed_sha = sha256(path)
    observed_bytes = path.stat().st_size
    if expected_sha and observed_sha != expected_sha:
        raise ValueError(
            f"SHA-256 mismatch for {path}: expected {expected_sha}, "
            f"observed {observed_sha}"
        )
    if expected_bytes and observed_bytes != int(expected_bytes):
        raise ValueError(
            f"Byte-size mismatch for {path}: expected {expected_bytes}, "
            f"observed {observed_bytes}"
        )


def _download(url: str, target: Path, *, max_bytes: int) -> None:
    if max_bytes <= 0:
        raise ValueError(f"A positive download limit is required for {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "GSMM-iHX308-reference-freezer/0.2"},
    )
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            with urllib.request.urlopen(request, timeout=180) as response:
                content_length = clean(response.headers.get("Content-Length"))
                if content_length and int(content_length) > max_bytes:
                    raise ValueError(
                        f"Download exceeds {max_bytes} byte limit: {content_length}"
                    )
                total = 0
                while block := response.read(1024 * 1024):
                    total += len(block)
                    if total > max_bytes:
                        raise ValueError(
                            f"Download exceeded {max_bytes} byte limit while streaming"
                        )
                    handle.write(block)
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
    os.replace(temporary, target)


def _materialize_direct(
    url: str,
    target: Path,
    expected_sha: str,
    expected_bytes: str,
    *,
    fetch: bool,
    max_bytes: int | None = None,
) -> None:
    limit = max_bytes or int(expected_bytes)
    if not target.is_file():
        if not fetch:
            raise FileNotFoundError(f"Offline mode: missing {target}")
        _download(url, target, max_bytes=limit)
    try:
        _verify_file(target, expected_sha, expected_bytes)
    except ValueError:
        if not fetch:
            raise
        target.unlink(missing_ok=True)
        _download(url, target, max_bytes=limit)
        _verify_file(target, expected_sha, expected_bytes)


def _extract_zip_member(
    archive: Path,
    member: str,
    target: Path,
    *,
    expected_bytes: int,
) -> None:
    if expected_bytes <= 0:
        raise ValueError("A positive extracted-member size is required")
    if Path(member).is_absolute() or ".." in Path(member).parts:
        raise ValueError(f"Unsafe ZIP member path: {member}")
    with zipfile.ZipFile(archive) as handle:
        matching = [info for info in handle.infolist() if info.filename == member]
        if not matching:
            raise ValueError(f"Archive {archive} does not contain {member!r}")
        if len(matching) != 1:
            raise ValueError(f"Archive {archive} contains duplicate member {member!r}")
        info = matching[0]
        if info.is_dir() or info.file_size != expected_bytes:
            raise ValueError(
                f"ZIP member size mismatch for {member}: expected {expected_bytes}, "
                f"observed {info.file_size}"
            )
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as output:
            temporary = Path(output.name)
            total = 0
            try:
                with handle.open(info) as source:
                    while block := source.read(1024 * 1024):
                        total += len(block)
                        if total > expected_bytes:
                            raise ValueError(
                                f"ZIP member {member} exceeded {expected_bytes} byte limit"
                            )
                        output.write(block)
            except Exception:
                temporary.unlink(missing_ok=True)
                raise
        if total != expected_bytes:
            temporary.unlink(missing_ok=True)
            raise ValueError(
                f"ZIP member {member} ended at {total} bytes; expected {expected_bytes}"
            )
        os.replace(temporary, target)


def validate_source_config(rows: Sequence[Mapping[str, str]]) -> None:
    seen: set[str] = set()
    for row in rows:
        identifier = clean(row.get("reference_id"))
        if not identifier or identifier in seen:
            raise ValueError(f"Missing or duplicate reference_id: {identifier!r}")
        seen.add(identifier)
        if clean(row.get("accessed")) > FREEZE_DATE:
            raise ValueError(f"{identifier}: access date is after freeze date")
        source_kind = clean(row.get("source_kind"))
        if source_kind not in {"existing_local", "direct_file", "zip_member", "metadata_only"}:
            raise ValueError(f"{identifier}: unsupported source_kind {source_kind!r}")
        available = clean(row.get("availability_status")).startswith(AVAILABLE_PREFIX)
        declared = as_bool(row["declared_crosswalk_eligible"])
        if available:
            for key in ("local_path", "sha256", "bytes", "license", "selected_version"):
                if not clean(row.get(key)):
                    raise ValueError(f"{identifier}: available source lacks {key}")
            if source_kind in {"direct_file", "zip_member"} and not clean(row.get("source_url")):
                raise ValueError(f"{identifier}: downloadable source lacks source_url")
            if source_kind == "zip_member" and not clean(row.get("archive_member")):
                raise ValueError(f"{identifier}: ZIP source lacks archive_member")
            if "with_phototrophic_exclusions" in clean(row.get("availability_status")):
                forbidden = set(clean(row.get("forbidden_transfer")).split(";"))
                required = {"photosynthesis", "chloroplast", "thylakoid"}
                if not required.issubset(forbidden):
                    raise ValueError(
                        f"{identifier}: phototrophic source lacks required transfer exclusions"
                    )
        elif declared:
            raise ValueError(f"{identifier}: unavailable source cannot enter crosswalk")
        if "githubusercontent.com" in clean(row.get("source_url")):
            commit = clean(row.get("commit"))
            if not re.fullmatch(r"[0-9a-f]{40}", commit):
                raise ValueError(f"{identifier}: GitHub raw source is not commit-pinned")
        if identifier == "iSO1949" and clean(row.get("doi")) != "10.5281/zenodo.10658527":
            raise ValueError("iSO1949 must use the version DOI")
        if identifier.startswith("AlphaGEM") and declared:
            raise ValueError("AlphaGEM is candidate-only at the freeze date")


def materialize_sources(
    root: Path,
    rows: Sequence[Mapping[str, str]],
    *,
    fetch: bool = True,
) -> list[dict[str, str]]:
    archive_dir = root / "data/external/hx308/reference_models/v02/source_archives"
    registry: list[dict[str, str]] = []
    for source in rows:
        row = {key: clean(value) for key, value in source.items()}
        identifier = row["reference_id"]
        local_path = root / row["local_path"] if row["local_path"] else None
        archive_path: Path | None = None
        source_kind = row["source_kind"]
        if source_kind == "existing_local":
            assert local_path is not None
            _verify_file(local_path, row["sha256"], row["bytes"])
        elif source_kind == "direct_file":
            assert local_path is not None
            _materialize_direct(
                row["source_url"],
                local_path,
                row["sha256"],
                row["bytes"],
                fetch=fetch,
                max_bytes=int(row["bytes"]),
            )
        elif source_kind == "zip_member":
            assert local_path is not None
            archive_path = archive_dir / f"{identifier}.zip"
            archive_limit = max(
                int(row["bytes"]) * 2,
                int(row["archive_bytes"]) if row["archive_bytes"] else 0,
            )
            _materialize_direct(
                row["source_url"],
                archive_path,
                row["archive_sha256"],
                row["archive_bytes"],
                fetch=fetch,
                max_bytes=archive_limit,
            )
            if not local_path.is_file() or sha256(local_path) != row["sha256"]:
                _extract_zip_member(
                    archive_path,
                    row["archive_member"],
                    local_path,
                    expected_bytes=int(row["bytes"]),
                )
            _verify_file(local_path, row["sha256"], row["bytes"])

        support_path = root / row["support_local_path"] if row["support_local_path"] else None
        if support_path is not None:
            _materialize_direct(
                row["support_url"],
                support_path,
                row["support_sha256"],
                row["support_bytes"],
                fetch=fetch,
                max_bytes=int(row["support_bytes"]),
            )

        output = {key: row.get(key, "") for key in REGISTRY_FIELDS}
        output.update({
            "file_status": "verified" if local_path is not None else "not_available",
            "file_sha256": sha256(local_path) if local_path is not None else "",
            "file_bytes": str(local_path.stat().st_size) if local_path is not None else "",
            "archive_local_path": str(archive_path.relative_to(root)) if archive_path else "",
            "archive_sha256": (
                sha256(archive_path)
                if archive_path and row["archive_sha256"]
                else row["archive_sha256"]
            ),
            "archive_bytes": (
                str(archive_path.stat().st_size)
                if archive_path and row["archive_bytes"]
                else row["archive_bytes"]
            ),
            "support_sha256": sha256(support_path) if support_path else "",
            "support_bytes": str(support_path.stat().st_size) if support_path else "",
        })
        registry.append(output)
    return registry


def load_module_patterns(path: Path) -> list[dict[str, Any]]:
    patterns: list[dict[str, Any]] = []
    seen: set[str] = set()
    for row in read_tsv(path):
        if row["module_id"] in seen:
            raise ValueError(f"Duplicate module pattern: {row['module_id']}")
        seen.add(row["module_id"])
        patterns.append({
            **row,
            "fields": tuple(row["pattern_fields"].split(";")),
            "compiled": re.compile(row["pattern"]),
        })
    if "PHOTOTROPHIC_EXCLUSION" not in seen:
        raise ValueError("Module policy lacks PHOTOTROPHIC_EXCLUSION")
    return patterns


def load_qa_policy(
    path: Path,
    reference_ids: set[str],
) -> dict[str, dict[str, str]]:
    allowed = {"entity_screen", "candidate_only", "format_blocked", "license_blocked"}
    policy: dict[str, dict[str, str]] = {}
    for row in read_tsv(path):
        identifier = row["reference_id"]
        if identifier in policy:
            raise ValueError(f"Duplicate reference QA policy: {identifier}")
        if row["expected_disposition"] not in allowed:
            raise ValueError(
                f"{identifier}: unsupported disposition {row['expected_disposition']!r}"
            )
        policy[identifier] = row
    if set(policy) != reference_ids:
        raise ValueError(
            "Reference QA policy IDs differ from source registry: "
            f"missing={sorted(reference_ids - set(policy))}, "
            f"extra={sorted(set(policy) - reference_ids)}"
        )
    return policy


def validate_supporting_resources(
    rows: Sequence[Mapping[str, str]],
    reference_ids: set[str],
) -> None:
    seen: set[tuple[str, str]] = set()
    for row in rows:
        key = (row["reference_id"], row["resource_id"])
        if key in seen:
            raise ValueError(f"Duplicate supporting resource: {key}")
        seen.add(key)
        if row["reference_id"] not in reference_ids:
            raise ValueError(f"Unknown supporting-resource reference: {row['reference_id']}")
        commit = clean(row.get("commit"))
        if commit and not re.fullmatch(r"[0-9a-f]{40}", commit):
            raise ValueError(f"{key}: commit is not a frozen 40-character SHA")
        if not clean(row.get("license")) or not clean(row.get("url")):
            raise ValueError(f"{key}: license and URL are required")


def load_compartment_exclusion_policy(
    path: Path,
    sources: Sequence[Mapping[str, str]],
) -> dict[str, dict[str, Any]]:
    """Load model-specific compartments that cannot transfer to HX308.

    Compartment identifiers are model-local.  The expected source names and
    interpreted roles make opaque identifiers such as iNS934 ``h``/``u``
    auditable instead of relying on a global naming convention.
    """
    phototrophic_ids = {
        row["reference_id"]
        for row in sources
        if "with_phototrophic_exclusions" in row["availability_status"]
    }
    policy: dict[str, dict[str, Any]] = {}
    for row in read_tsv(path):
        identifier = row["reference_id"]
        if identifier in policy:
            raise ValueError(f"Duplicate compartment-exclusion policy: {identifier}")
        compartment_ids = tuple(filter(None, row["excluded_compartment_ids"].split(";")))
        expected_names = tuple(row["expected_compartment_names"].split(";"))
        roles = tuple(row["interpreted_biological_roles"].split(";"))
        if not compartment_ids or not (
            len(compartment_ids) == len(expected_names) == len(roles)
        ):
            raise ValueError(
                f"{identifier}: compartment IDs, names and roles must align"
            )
        expected_count = int(row["expected_excluded_reaction_count"])
        if expected_count <= 0:
            raise ValueError(f"{identifier}: expected exclusion count must be positive")
        policy[identifier] = {
            **row,
            "compartment_ids": compartment_ids,
            "expected_names": expected_names,
            "roles": roles,
            "expected_count": expected_count,
        }
    if set(policy) != phototrophic_ids:
        raise ValueError(
            "Compartment-exclusion policy IDs differ from phototrophic sources: "
            f"missing={sorted(phototrophic_ids - set(policy))}, "
            f"extra={sorted(set(policy) - phototrophic_ids)}"
        )
    return policy


def _model_file_format(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix == ".json":
        return "cobra_json"
    if suffix in {".xml", ".sbml"}:
        return "sbml"
    raise ValueError(f"Unsupported model artifact format: {path}")


def _load_model(path: Path, file_format: str) -> Any:
    if file_format == "cobra_json":
        return load_json_model(path)
    if file_format == "sbml":
        return read_sbml_model(str(path))
    raise ValueError(f"Unsupported model artifact format: {file_format}")


def _sbml_structure(path: Path) -> dict[str, Any]:
    document = libsbml.readSBMLFromFile(str(path))
    model = document.getModel()
    errors = [
        {
            "id": document.getError(index).getErrorId(),
            "severity": document.getError(index).getSeverityAsString(),
            "line": document.getError(index).getLine(),
            "message": single_line(document.getError(index).getMessage()),
        }
        for index in range(document.getNumErrors())
        if document.getError(index).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
    ]
    if model is None:
        return {
            "status": "FAIL_no_model", "level": "", "version": "",
            "errors": errors, "reactions": "", "metabolites": "",
            "compartments": "", "genes": "",
        }
    genes = 0
    fbc = model.getPlugin("fbc")
    if fbc is not None and hasattr(fbc, "getNumGeneProducts"):
        genes = fbc.getNumGeneProducts()
    return {
        "status": "PASS" if not errors else "PASS_WITH_SBML_ERRORS",
        "level": document.getLevel(),
        "version": document.getVersion(),
        "errors": errors,
        "reactions": model.getNumReactions(),
        "metabolites": model.getNumSpecies(),
        "compartments": model.getNumCompartments(),
        "genes": genes,
    }


def _module_counts(model: Any, patterns: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    counts: Counter[str] = Counter()
    for reaction in model.reactions:
        values = {
            "reaction_id": reaction.id,
            "name": reaction.name or "",
            "subsystem": reaction.subsystem or "",
        }
        for pattern in patterns:
            text = "\n".join(values.get(field, "") for field in pattern["fields"])
            if pattern["compiled"].search(text):
                counts[pattern["module_id"]] += 1
    return {pattern["module_id"]: counts[pattern["module_id"]] for pattern in patterns}


def _phototrophic_exclusions(
    model: Any,
    patterns: Sequence[Mapping[str, Any]],
    reference_id: str,
    compartment_policy: Mapping[str, Any] | None,
) -> tuple[list[dict[str, str]], int, int]:
    """Return the union of phototrophic text and forbidden-compartment hits."""
    pattern = next(
        item for item in patterns
        if item["module_id"] == "PHOTOTROPHIC_EXCLUSION"
    )
    excluded_ids = set(
        compartment_policy["compartment_ids"] if compartment_policy else ()
    )
    if compartment_policy:
        for compartment_id, expected_name in zip(
            compartment_policy["compartment_ids"],
            compartment_policy["expected_names"],
            strict=True,
        ):
            observed_name = model.compartments.get(compartment_id)
            if observed_name != expected_name:
                raise ValueError(
                    f"{reference_id}: compartment {compartment_id!r} name mismatch; "
                    f"expected {expected_name!r}, observed {observed_name!r}"
                )

    rows: list[dict[str, str]] = []
    pattern_count = 0
    compartment_count = 0
    for reaction in model.reactions:
        values = {
            "reaction_id": reaction.id,
            "name": reaction.name or "",
            "subsystem": reaction.subsystem or "",
        }
        text = "\n".join(values.get(field, "") for field in pattern["fields"])
        matched = pattern["compiled"].search(text)
        matching_compartments = sorted(set(reaction.compartments) & excluded_ids)
        if matched:
            pattern_count += 1
        if matching_compartments:
            compartment_count += 1
        if not matched and not matching_compartments:
            continue
        if matched and matching_compartments:
            exclusion_type = "pattern_and_forbidden_compartment"
        elif matched:
            exclusion_type = "phototrophic_pattern"
        else:
            exclusion_type = "forbidden_compartment"
        rows.append({
            "reference_id": reference_id,
            "entity_type": "reaction",
            "entity_id": reaction.id,
            "exclusion_type": exclusion_type,
            "matched_pattern": single_line(matched.group(0)) if matched else "",
            "excluded_compartments": ";".join(matching_compartments),
            "reason": (
                "Phototrophic reaction text and/or a model-local chloroplast or "
                "thylakoid compartment is outside heterotrophic HX308 scope."
            ),
        })
    rows.sort(key=lambda row: (row["reference_id"], row["entity_id"]))
    if compartment_policy and len(rows) != compartment_policy["expected_count"]:
        raise ValueError(
            f"{reference_id}: expected {compartment_policy['expected_count']} "
            f"phototrophic exclusions, observed {len(rows)}"
        )
    return rows, pattern_count, compartment_count


def _balance_counts(model: Any) -> tuple[Counter[str], Counter[str]]:
    mass: Counter[str] = Counter()
    charge: Counter[str] = Counter()
    for reaction in model.reactions:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mass_status, charge_status = classify_balance(reaction)
        except (TypeError, ValueError):
            # Published models can contain symbolic or otherwise unparsable
            # formulas.  Preserve that as an incomplete chemistry state rather
            # than failing the entire model audit.  Charge remains independently
            # auditable when every participating metabolite has a charge.
            mass_status = "incomplete_invalid_formula"
            if reaction.boundary or "biomass" in reaction.id.lower() or "biomass" in (reaction.name or "").lower():
                charge_status = "not_applicable_modeling_construct"
            elif any(metabolite.charge is None for metabolite in reaction.metabolites):
                charge_status = "incomplete_missing_charge"
            else:
                imbalance = sum(
                    float(coefficient) * float(metabolite.charge)
                    for metabolite, coefficient in reaction.metabolites.items()
                )
                charge_status = "unbalanced" if abs(imbalance) > 1e-9 else "balanced"
        mass[mass_status] += 1
        charge[charge_status] += 1
    return mass, charge


def _incomplete_count(counter: Mapping[str, int]) -> int:
    return sum(value for key, value in counter.items() if key.startswith("incomplete_"))


def audit_reference(
    root: Path,
    registry_row: Mapping[str, str],
    patterns: Sequence[Mapping[str, Any]],
    compartment_policy: Mapping[str, Any] | None = None,
    entity_exclusions: list[dict[str, str]] | None = None,
) -> dict[str, str]:
    identifier = registry_row["reference_id"]
    expected = registry_row["expected_disposition"]
    available = registry_row["availability_status"].startswith(AVAILABLE_PREFIX)
    if not available:
        return {key: value for key, value in {
            **{field: "" for field in QC_FIELDS},
            "reference_id": identifier,
            "availability_status": registry_row["availability_status"],
            "expected_disposition": expected,
            "actual_disposition": "metadata_only",
            "file_identity_status": "NOT_APPLICABLE",
            "sbml_parse_status": "NOT_APPLICABLE",
            "cobra_import_status": "NOT_APPLICABLE",
            "license_status": "NOT_APPLICABLE_METADATA",
            "applicability_status": "CANDIDATE_OR_METADATA_ONLY",
            "entity_filter_required": "not_applicable",
            "crosswalk_eligible": "false",
            "qa_status": "METADATA_ONLY",
            "qa_notes": single_line(registry_row["notes"]),
        }.items()}

    path = root / registry_row["local_path"]
    _verify_file(path, registry_row["file_sha256"], registry_row["file_bytes"])
    file_format = _model_file_format(path)
    if file_format == "sbml":
        structure = _sbml_structure(path)
    else:
        structure = {
            "status": "NOT_APPLICABLE_COBRA_JSON",
            "level": "",
            "version": "",
            "errors": [],
            "reactions": "",
            "metabolites": "",
            "compartments": "",
            "genes": "",
        }
    notes: list[str] = []
    try:
        stderr = io.StringIO()
        with warnings.catch_warnings(record=True) as caught, contextlib.redirect_stderr(stderr):
            warnings.simplefilter("always")
            model = _load_model(path, file_format)
        cobra_status = "PASS"
        if caught:
            notes.append(f"cobra_warnings={len(caught)}")
        if stderr.getvalue().strip():
            notes.append("cobra_stderr_captured")
    except Exception as error:  # exact failure is preserved in the tracked audit
        model = None
        cobra_status = f"FAIL_{type(error).__name__}"
        notes.append(f"cobra_import_error={single_line(error)[:500]}")

    result: dict[str, Any] = {field: "" for field in QC_FIELDS}
    result.update({
        "reference_id": identifier,
        "availability_status": registry_row["availability_status"],
        "expected_disposition": expected,
        "file_format": file_format,
        "file_identity_status": "PASS",
        "sbml_parse_status": structure["status"],
        "sbml_level": structure["level"],
        "sbml_version": structure["version"],
        "sbml_error_count": len(structure["errors"]),
        "sbml_error_codes": ";".join(
            f"{code}:{count}"
            for code, count in sorted(
                Counter(error["id"] for error in structure["errors"]).items()
            )
        ),
        "sbml_error_details_json": json.dumps(
            structure["errors"], sort_keys=True, separators=(",", ":")
        ),
        "cobra_import_status": cobra_status,
        "reaction_count": structure["reactions"],
        "metabolite_count": structure["metabolites"],
        "gene_count": structure["genes"],
        "compartment_count": structure["compartments"],
    })
    entity_filter_reasons: list[str] = []
    if model is not None:
        mass, charge = _balance_counts(model)
        module_counts = _module_counts(model, patterns)
        phototrophic_rows, pattern_count, compartment_count = (
            _phototrophic_exclusions(
                model, patterns, identifier, compartment_policy
            )
        )
        if entity_exclusions is not None:
            entity_exclusions.extend(phototrophic_rows)
        compartments = sorted(model.compartments)
        objective_reactions = [
            reaction for reaction in model.reactions
            if abs(float(reaction.objective_coefficient)) > 0
        ]
        portable = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
        reaction_nonportable = sum(not portable.fullmatch(item.id) for item in model.reactions)
        metabolite_nonportable = sum(
            not portable.fullmatch(item.id) for item in model.metabolites
        )
        gene_nonportable = sum(not portable.fullmatch(item.id) for item in model.genes)
        invalid_bounds = sum(r.lower_bound > r.upper_bound for r in model.reactions)
        result.update({
            "reaction_count": len(model.reactions),
            "metabolite_count": len(model.metabolites),
            "gene_count": len(model.genes),
            "compartment_count": len(compartments),
            "compartments": ";".join(compartments),
            "objective_reaction_count": len(objective_reactions),
            "gpr_reaction_count": sum(bool(r.gene_reaction_rule.strip()) for r in model.reactions),
            "metabolites_with_formula": sum(bool((m.formula or "").strip()) for m in model.metabolites),
            "metabolites_with_charge": sum(m.charge is not None for m in model.metabolites),
            "mass_balanced_reactions": mass["balanced"],
            "mass_unbalanced_reactions": mass["unbalanced"],
            "mass_incomplete_missing_formula_reactions": mass["incomplete_missing_formula"],
            "mass_incomplete_generic_formula_reactions": mass["incomplete_generic_formula"],
            "mass_incomplete_invalid_formula_reactions": mass["incomplete_invalid_formula"],
            "mass_not_applicable_reactions": mass["not_applicable_modeling_construct"],
            "charge_balanced_reactions": charge["balanced"],
            "charge_unbalanced_reactions": charge["unbalanced"],
            "charge_incomplete_missing_charge_reactions": charge["incomplete_missing_charge"],
            "charge_not_applicable_reactions": charge["not_applicable_modeling_construct"],
            "invalid_bound_reactions": invalid_bounds,
            "reaction_nonportable_identifier_count": reaction_nonportable,
            "metabolite_nonportable_identifier_count": metabolite_nonportable,
            "gene_nonportable_identifier_count": gene_nonportable,
            "nonportable_identifier_count": (
                reaction_nonportable + metabolite_nonportable + gene_nonportable
            ),
            "target_modules_present": ";".join(
                key for key, value in module_counts.items()
                if value and key != "PHOTOTROPHIC_EXCLUSION"
            ),
            "module_counts_json": json.dumps(module_counts, sort_keys=True, separators=(",", ":")),
            "phototrophic_pattern_reactions": pattern_count,
            "phototrophic_compartment_reactions": compartment_count,
            "phototrophic_exclusion_reactions": len(phototrophic_rows),
            "excluded_compartment_ids": (
                ";".join(compartment_policy["compartment_ids"])
                if compartment_policy else ""
            ),
            "excluded_compartment_names": (
                ";".join(compartment_policy["expected_names"])
                if compartment_policy else ""
            ),
        })
        reason_checks = (
            (structure["errors"], "sbml_validation_errors"),
            (mass["unbalanced"], "mass_unbalanced"),
            (mass["incomplete_missing_formula"], "mass_missing_formula"),
            (mass["incomplete_generic_formula"], "mass_generic_formula"),
            (mass["incomplete_invalid_formula"], "mass_invalid_formula"),
            (mass["not_applicable_modeling_construct"], "modeling_constructs"),
            (charge["unbalanced"], "charge_unbalanced"),
            (charge["incomplete_missing_charge"], "charge_missing"),
            (invalid_bounds, "invalid_bounds"),
            (reaction_nonportable, "reaction_nonportable_ids"),
            (metabolite_nonportable, "metabolite_nonportable_ids"),
            (gene_nonportable, "gene_nonportable_ids"),
            (len(phototrophic_rows), "phototrophic_entities"),
        )
        entity_filter_reasons = [reason for count, reason in reason_checks if count]
    forbidden = registry_row["forbidden_transfer"]
    if "photosynthesis" in forbidden:
        applicability = "PASS_WITH_PHOTOTROPHIC_EXCLUSIONS"
    elif "kcat_values" in forbidden:
        applicability = "PASS_MECHANISM_ONLY"
    else:
        applicability = "PASS_WITH_SPECIES_SPECIFIC_FILTERS"
    license_use = registry_row["license_use_status"]
    if license_use.startswith("allowed_"):
        license_status = "PASS_RECORDED"
    elif license_use.startswith("local_research_"):
        license_status = "PASS_LOCAL_RESEARCH_ONLY"
    else:
        license_status = "BLOCKED_LICENSE_SCOPE"
    declared = as_bool(registry_row["declared_crosswalk_eligible"])
    structure_usable = file_format == "cobra_json" or structure["status"].startswith("PASS")
    if model is None or not structure_usable:
        actual = "format_blocked"
        qa_status = "BLOCKED_FORMAT_OR_IMPORT"
    elif license_status.startswith("BLOCKED"):
        actual = "license_blocked"
        qa_status = "BLOCKED_LICENSE_SCOPE"
    elif not declared:
        actual = "candidate_only"
        qa_status = (
            "PASS_CANDIDATE_ONLY_WITH_ENTITY_FILTERS"
            if entity_filter_reasons else "PASS_CANDIDATE_ONLY_CLEAN"
        )
    else:
        actual = "entity_screen"
        qa_status = (
            "PASS_TO_ENTITY_SCREEN_WITH_FILTERS"
            if entity_filter_reasons else "PASS_TO_ENTITY_SCREEN_CLEAN"
        )
    eligible = actual == "entity_screen"
    if actual != expected:
        notes.append(f"disposition_mismatch_expected={expected}_actual={actual}")
    result.update({
        "actual_disposition": actual,
        "license_status": license_status,
        "applicability_status": applicability,
        "entity_filter_required": str(bool(entity_filter_reasons)).lower(),
        "entity_filter_reason_codes": ";".join(entity_filter_reasons),
        "crosswalk_eligible": str(eligible).lower(),
        "qa_status": qa_status,
        "qa_notes": single_line(";".join(notes)),
    })
    return {key: str(result.get(key, "")) for key in QC_FIELDS}


def _artifact_record(path: Path, root: Path) -> dict[str, Any]:
    return {
        "path": str(path.relative_to(root)),
        "sha256": sha256(path),
        "bytes": path.stat().st_size,
    }


def validate_output_directory(root: Path, output_dir: Path) -> Path:
    """Restrict generated tracked artifacts to the repository reports tree."""
    root = root.resolve()
    allowed = (root / "reports").resolve()
    resolved = output_dir.resolve()
    try:
        relative = resolved.relative_to(allowed)
    except ValueError as error:
        raise ValueError(
            f"Reference output must be inside {allowed}; observed {resolved}"
        ) from error
    if not relative.parts:
        raise ValueError(
            f"Reference output must be a subdirectory of {allowed}, not the reports root"
        )
    return resolved


def evaluate_bundle_qa(audits: Sequence[Mapping[str, str]]) -> dict[str, Any]:
    mismatches = [
        {
            "reference_id": row["reference_id"],
            "expected": row["expected_disposition"],
            "actual": row["actual_disposition"],
        }
        for row in audits
        if row["expected_disposition"] != row["actual_disposition"]
    ]
    return {
        "status": (
            "PASS_WITH_DECLARED_LIMITATIONS" if not mismatches
            else "FAIL_QA_POLICY_MISMATCH"
        ),
        "mismatches": mismatches,
    }


def _schema() -> dict[str, Any]:
    return {
        "schema_version": "ihx308-v0.2-reference-library-1",
        "freeze_date": FREEZE_DATE,
        "canonical_states": {
            "availability_status": [
                "available", "available_restricted_derivatives",
                "available_mechanism_only", "available_with_phototrophic_exclusions",
                "available_candidate_only", "candidate_source_unavailable",
            ],
            "actual_disposition": [
                "entity_screen", "candidate_only", "format_blocked",
                "license_blocked", "metadata_only",
            ],
            "qa_status": [
                "PASS_TO_ENTITY_SCREEN_CLEAN", "PASS_TO_ENTITY_SCREEN_WITH_FILTERS",
                "PASS_CANDIDATE_ONLY_CLEAN",
                "PASS_CANDIDATE_ONLY_WITH_ENTITY_FILTERS",
                "BLOCKED_FORMAT_OR_IMPORT", "BLOCKED_LICENSE_SCOPE", "METADATA_ONLY",
            ],
            "entity_exclusion_type": [
                "phototrophic_pattern", "forbidden_compartment",
                "pattern_and_forbidden_compartment",
            ],
        },
        "rules": [
            "crosswalk_eligible means eligible to enter per-entity screening, not that any entity passed.",
            "Every model with entity_filter_required=true must apply all listed reason-code filters.",
            "Screening eligibility does not authorize reaction activation or whole-model transfer.",
            "Phototrophic exclusion is the union of reaction text matches and every reaction touching a frozen model-local chloroplast or thylakoid compartment.",
            "Models sharing a source_family are correlated evidence, not independent votes.",
            "eciYali5 kcat and protein-pool parameters are not transferable.",
            "iRhto1120 C/N are correlated variants from one source family.",
            "AlphaGEM has a frozen licensed artifact but remains candidate-only by evidence policy.",
        ],
        "registry_fields": list(REGISTRY_FIELDS),
        "qc_fields": list(QC_FIELDS),
        "entity_exclusion_fields": list(ENTITY_EXCLUSION_FIELDS),
    }


def _readme(
    registry: Sequence[Mapping[str, str]],
    qc: Sequence[Mapping[str, str]],
    supporting_resources: Sequence[Mapping[str, str]],
) -> str:
    qc_by_id = {row["reference_id"]: row for row in qc}
    available = sum(row["availability_status"].startswith(AVAILABLE_PREFIX) for row in registry)
    eligible = sum(row["crosswalk_eligible"] == "true" for row in qc)
    blocked = sum(row["qa_status"].startswith("BLOCKED") for row in qc)
    candidates = sum(row["actual_disposition"] == "candidate_only" for row in qc)
    lines = [
        "# iHX308 v0.2 reference-model freeze",
        "",
        f"Freeze date: `{FREEZE_DATE}`. Registered sources: **{len(registry)}**; materialized models: "
        f"**{available}**; eligible to enter per-entity screening: **{eligible}**; "
        f"policy candidate-only artifacts: **{candidates}**; declared model-level blocks: **{blocked}**.",
        "",
        "Raw model and support files are retained under ignored `data/external/` paths. The tracked registry "
        "records exact versions, commits, licenses, scopes, hashes and byte sizes. "
        f"A separate registry freezes **{len(supporting_resources)}** code/data/support resources.",
        "",
        "| Reference | Tier | Selected version | Availability | QA disposition | Entity screen | Filters | Photo exclusions |",
        "| --- | ---: | --- | --- | --- | --- | --- | ---: |",
    ]
    for row in registry:
        audit = qc_by_id[row["reference_id"]]
        lines.append(
            f"| `{row['reference_id']}` | {row['reference_tier']} | {row['selected_version']} | "
            f"{row['availability_status']} | {audit['actual_disposition']} | "
            f"{audit['crosswalk_eligible']} | {audit['entity_filter_required']} | "
            f"{audit['phototrophic_exclusion_reactions'] or 0} |"
        )
    lines.extend([
        "",
        "## Interpretation gates",
        "",
        "- `crosswalk_eligible=true` only allows a model to enter per-entity screening. It is not an entity "
        "pass, model merge, reaction activation, or independent evidence vote.",
        "- Paper-linked MIT-licensed `iRhto1120C` and `iRhto1120N` JSON artifacts are both frozen and "
        "audited. They share one source family and cannot count as independent evidence.",
        "- AlphaGEM code (GPL-3.0), Figshare v2 resources (CC-BY-4.0), and the author R. toruloides model "
        "repository (MIT) are frozen to exact versions. The model remains candidate-only because a single "
        "generative source family cannot activate or accept reactions.",
        "- Every model entering the screen still has explicit chemistry, charge, identifier, construct, or "
        "scope filters in `reference_model_qc.tsv`; no model is labeled entity-clean by omission.",
        "- `iNS934`, `iSO1949` and `iLB1027_lipid` contribute non-phototrophic lipid chemistry only. The "
        "normalized `reference_entity_exclusions.tsv` is the union of explicit phototrophic text matches and "
        "every reaction touching frozen source-local chloroplast/thylakoid compartments (963, 980 and 691 "
        "reactions respectively). Calvin-cycle directions and light-specific biomass or maintenance parameters "
        "remain non-transferable.",
        "- `iYali5` and `eciYali5` share one source family. The ec model is mechanism-only; kcat and protein-pool "
        "parameters are explicitly forbidden from transfer.",
        "",
        "## Rebuild",
        "",
        "```bash",
        "./.venv/modeling/bin/python scripts/freeze_hx308_v02_references.py",
        "./.venv/modeling/bin/python scripts/freeze_hx308_v02_references.py --offline",
        "```",
        "",
        "Custom output directories must be subdirectories of the repository `reports/` tree so every manifest "
        "path remains portable and repository-relative.",
        "",
    ])
    return "\n".join(lines)


def build_reference_library(
    root: Path,
    output_dir: Path,
    *,
    fetch: bool = True,
    source_config: Path | None = None,
    module_config: Path | None = None,
    qa_policy_config: Path | None = None,
    supporting_config: Path | None = None,
    compartment_exclusion_config: Path | None = None,
) -> dict[str, Any]:
    output_dir = validate_output_directory(root, output_dir)
    source_config = source_config or root / "config/hx308_v02_reference_sources.tsv"
    module_config = module_config or root / "config/hx308_v02_reference_module_patterns.tsv"
    qa_policy_config = (
        qa_policy_config or root / "config/hx308_v02_reference_qa_policy.tsv"
    )
    supporting_config = (
        supporting_config
        or root / "config/hx308_v02_reference_supporting_resources.tsv"
    )
    compartment_exclusion_config = (
        compartment_exclusion_config
        or root / "config/hx308_v02_reference_compartment_exclusions.tsv"
    )
    sources = read_tsv(source_config)
    validate_source_config(sources)
    reference_ids = {row["reference_id"] for row in sources}
    qa_policy = load_qa_policy(qa_policy_config, reference_ids)
    supporting_resources = read_tsv(supporting_config)
    validate_supporting_resources(supporting_resources, reference_ids)
    compartment_exclusions = load_compartment_exclusion_policy(
        compartment_exclusion_config, sources
    )
    patterns = load_module_patterns(module_config)
    registry = materialize_sources(root, sources, fetch=fetch)
    for row in registry:
        row["expected_disposition"] = qa_policy[row["reference_id"]][
            "expected_disposition"
        ]
    entity_exclusion_rows: list[dict[str, str]] = []
    audits = [
        audit_reference(
            root,
            row,
            patterns,
            compartment_exclusions.get(row["reference_id"]),
            entity_exclusion_rows,
        )
        for row in registry
    ]
    qa_evaluation = evaluate_bundle_qa(audits)

    output_dir.mkdir(parents=True, exist_ok=True)
    registry_path = output_dir / "reference_model_registry.tsv"
    qc_path = output_dir / "reference_model_qc.tsv"
    supporting_path = output_dir / "reference_supporting_resources.tsv"
    exclusion_path = output_dir / "reference_entity_exclusions.tsv"
    schema_path = output_dir / "reference_model_schema.json"
    readme_path = output_dir / "README.md"
    write_tsv(registry_path, REGISTRY_FIELDS, registry)
    write_tsv(qc_path, QC_FIELDS, audits)
    write_tsv(
        supporting_path,
        tuple(supporting_resources[0]),
        supporting_resources,
    )
    write_tsv(exclusion_path, ENTITY_EXCLUSION_FIELDS, entity_exclusion_rows)
    write_json(schema_path, _schema())
    readme_path.write_text(
        _readme(registry, audits, supporting_resources), encoding="utf-8"
    )

    available = sum(row["availability_status"].startswith(AVAILABLE_PREFIX) for row in registry)
    eligible = sum(row["crosswalk_eligible"] == "true" for row in audits)
    blocked = sum(row["qa_status"].startswith("BLOCKED") for row in audits)
    counts = {
        "registered_sources": len(registry),
        "materialized_models": available,
        "metadata_without_model": len(registry) - available,
        "entity_screening_eligible_models": eligible,
        "policy_candidate_only_models": sum(
            row["actual_disposition"] == "candidate_only" for row in audits
        ),
        "declared_model_level_blocks": blocked,
        "entity_filter_required_models": sum(
            row["entity_filter_required"] == "true" for row in audits
        ),
        "qa_policy_mismatches": len(qa_evaluation["mismatches"]),
        "phototrophic_scope_filtered_models": sum(
            row["applicability_status"] == "PASS_WITH_PHOTOTROPHIC_EXCLUSIONS"
            for row in audits
        ),
        "phototrophic_excluded_reactions": len(entity_exclusion_rows),
    }
    manifest_path = output_dir / "reference_model_manifest.json"
    manifest: dict[str, Any] = {
        "schema_version": "ihx308-v0.2-reference-library-manifest-1",
        "created": FREEZE_DATE,
        "freeze_date": FREEZE_DATE,
        "qa_status": qa_evaluation["status"],
        "qa_evaluation": qa_evaluation,
        "counts": counts,
        "tool_versions": {
            "python": platform.python_version(),
            "cobra": importlib.metadata.version("cobra"),
            "python-libsbml": importlib.metadata.version("python-libsbml"),
        },
        "source_configs": {
            "reference_sources": _artifact_record(source_config, root),
            "module_patterns": _artifact_record(module_config, root),
            "qa_policy": _artifact_record(qa_policy_config, root),
            "supporting_resources": _artifact_record(supporting_config, root),
            "compartment_exclusions": _artifact_record(
                compartment_exclusion_config, root
            ),
        },
        "raw_artifacts": [
            {
                "reference_id": row["reference_id"],
                "path": row["local_path"],
                "sha256": row["file_sha256"],
                "bytes": int(row["file_bytes"]) if row["file_bytes"] else None,
                "availability_status": row["availability_status"],
            }
            for row in registry
        ],
        "artifacts": {},
    }
    write_json(manifest_path, manifest)
    artifacts = {
        "registry": _artifact_record(registry_path, root),
        "qc": _artifact_record(qc_path, root),
        "supporting_resources": _artifact_record(supporting_path, root),
        "entity_exclusions": _artifact_record(exclusion_path, root),
        "schema": _artifact_record(schema_path, root),
        "readme": _artifact_record(readme_path, root),
    }
    manifest["artifacts"] = artifacts
    write_json(manifest_path, manifest)
    return manifest
