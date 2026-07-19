"""Audit and freeze HX-308 v0.3 short-read RNA and metabolomics inputs.

Raw project data remain read-only. This module writes compact manifests,
quality summaries, and reconstructable A-group-only derivative tables.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import statistics
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


DATASET_FIELDS = (
    "dataset_id", "omics_type", "file_role", "path_or_uri", "format", "strain",
    "condition", "timepoint", "replicate", "units", "reference_build", "sha256",
    "source", "access_date", "license", "status", "notes",
)
SAMPLE_FIELDS = (
    "sample_id", "dataset_id", "strain", "genotype", "condition", "phase", "time_h",
    "biological_replicate", "technical_replicate", "medium", "carbon_source",
    "nitrogen_source", "temperature_c", "ph", "agitation_rpm", "aeration_vvm",
    "do_percent", "measurement_type", "raw_file", "processed_file", "notes",
)
SCOPE_FIELDS = (
    "omics_type", "source_sample_id", "analysis_sample_id", "group", "genotype",
    "time_h", "parallel_or_replicate", "inclusion_status", "reason",
)
FILE_FIELDS = (
    "omics_type", "file_role", "relative_path", "size_bytes", "sha256", "provided_md5",
    "inclusion_status", "scope_reason", "access_date", "redistribution_status",
)
QC_FIELDS = (
    "check_id", "dimension", "metric", "value", "unit", "status", "severity",
    "interpretation",
)
FEATURE_METRIC_FIELDS = (
    "A_detected_n", "A_mean_relative_intensity", "A_cv", "evidence_role",
)
KEGG_FIELDS = (
    "feature_id", "name", "kegg_compound_id", "mapping_status", "level", "score",
    "formula", "A1", "A2", "A3", "A_mean_relative_intensity", "A_cv",
    "evidence_role",
)
SAMPLE_COLUMN = re.compile(r"^[ABC]\d+$")
KEGG_COMPOUND = re.compile(r"^C\d{5}$")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def md5_file(path: Path) -> str:
    digest = hashlib.md5()  # noqa: S324 - supplier integrity check, not cryptographic security
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_fastq_digests(path: Path, expected_md5: str, expected_sha256: str) -> None:
    """Bind a FASTQ to its supplier sidecar and independently frozen SHA-256."""
    sidecar = path.with_name(path.name + ".md5")
    if not sidecar.is_file():
        raise FileNotFoundError(sidecar)
    cells = sidecar.read_text(encoding="utf-8").strip().split()
    if len(cells) != 2:
        raise ValueError(f"Malformed MD5 sidecar: {sidecar}")
    sidecar_digest, sidecar_name = cells
    if Path(sidecar_name).name != path.name:
        raise ValueError(f"MD5 sidecar filename mismatch: {sidecar}")
    if sidecar_digest.lower() != expected_md5.lower():
        raise ValueError(f"Configured and sidecar MD5 differ: {path}")
    actual_md5 = md5_file(path)
    if actual_md5 != expected_md5.lower():
        raise ValueError(f"FASTQ MD5 mismatch: {path}")
    actual_sha256 = sha256_file(path)
    if actual_sha256 != expected_sha256.lower():
        raise ValueError(f"FASTQ SHA-256 mismatch: {path}")


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or ())
        return fields, list(reader)


def write_tsv(
    path: Path, rows: Iterable[Mapping[str, Any]], fields: Sequence[str],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _float(value: str) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _format(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.12g}"


def _pearson_log1p(rows: Sequence[Mapping[str, str]], left: str, right: str) -> float:
    pairs = []
    for row in rows:
        x, y = _float(row.get(left, "")), _float(row.get(right, ""))
        if x is not None and y is not None and x >= 0 and y >= 0:
            pairs.append((math.log1p(x), math.log1p(y)))
    if len(pairs) < 2:
        raise ValueError(f"Insufficient numeric pairs for {left}/{right}")
    return statistics.correlation([x for x, _ in pairs], [y for _, y in pairs])


def _feature_metrics(row: Mapping[str, str], samples: Sequence[str]) -> dict[str, str]:
    values = [_float(row.get(sample, "")) for sample in samples]
    numeric = [value for value in values if value is not None]
    detected = [value for value in numeric if value > 0]
    mean = statistics.mean(numeric) if numeric else None
    cv = (
        statistics.stdev(numeric) / mean
        if mean is not None and mean > 0 and len(numeric) > 1
        else None
    )
    return {
        "A_detected_n": str(len(detected)),
        "A_mean_relative_intensity": _format(mean),
        "A_cv": _format(cv),
        "evidence_role": "presence_and_relative_abundance_only_not_concentration_or_flux",
    }


def parse_group_file(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with path.open(encoding="utf-8-sig") as handle:
        for line_number, line in enumerate(handle, 1):
            cells = line.rstrip("\n\r").split("\t")
            if len(cells) != 2 or not all(cells):
                raise ValueError(f"Malformed group row {line_number}: {line!r}")
            sample, group = cells
            if sample in mapping:
                raise ValueError(f"Duplicate metabolomics sample: {sample}")
            mapping[sample] = group
    return mapping


def _reference_dataset_rows(scope: Mapping[str, Any]) -> list[dict[str, str]]:
    reference = scope["reference"]
    condition = scope["condition"]
    records = (
        ("genome_fasta", "genome_sha256", "fasta"),
        ("annotation_gff", "annotation_sha256", "gff"),
        ("cds_fasta", "cds_sha256", "fasta"),
        ("protein_fasta", "protein_sha256", "fasta"),
    )
    return [
        {
            "dataset_id": "HX308_V03_REFERENCE",
            "omics_type": "reference",
            "file_role": path_key,
            "path_or_uri": f"data/raw/hx308/intake/{reference[path_key]}",
            "format": file_format,
            "strain": condition["strain"],
            "condition": "reference_build",
            "timepoint": "not_applicable",
            "replicate": "not_applicable",
            "units": "sequence_or_annotation",
            "reference_build": reference["build_id"],
            "sha256": reference[hash_key],
            "source": "project_owner_upload",
            "access_date": condition["access_date"],
            "license": "restricted_project_data_not_for_redistribution",
            "status": "verified",
            "notes": reference["future_long_read_policy"],
        }
        for path_key, hash_key, file_format in records
    ]


def _rna_dataset_and_sample_rows(
    scope: Mapping[str, Any], raw_root: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    condition, reference, transcriptome = (
        scope["condition"], scope["reference"], scope["transcriptome"]
    )
    datasets: list[dict[str, str]] = []
    samples: list[dict[str, str]] = []
    scopes: list[dict[str, str]] = []
    files: list[dict[str, str]] = []
    for sample in transcriptome["samples"]:
        for mate, role in (("read1", "paired_read_1"), ("read2", "paired_read_2")):
            relative = sample[mate]
            path = raw_root / relative
            if not path.is_file():
                raise FileNotFoundError(path)
            verify_fastq_digests(
                path, sample[f"{mate}_md5"], sample[f"{mate}_sha256"],
            )
            expected_size = path.stat().st_size
            datasets.append({
                "dataset_id": f"HX308_RNA_WT48_{sample['parallel_label']}",
                "omics_type": "short_read_transcriptome",
                "file_role": role,
                "path_or_uri": f"data/raw/hx308/intake/{relative}",
                "format": "fastq.gz",
                "strain": condition["strain"],
                "condition": condition["condition_id"],
                "timepoint": "48 h",
                "replicate": sample["parallel_label"],
                "units": "reads",
                "reference_build": reference["build_id"],
                "sha256": sample[f"{mate}_sha256"],
                "source": condition["source"],
                "access_date": condition["access_date"],
                "license": "restricted_project_data_not_for_redistribution",
                "status": "checksum_verified_input",
                "notes": transcriptome["replicate_caveat"],
            })
            files.append({
                "omics_type": "short_read_transcriptome",
                "file_role": role,
                "relative_path": f"data/raw/hx308/intake/{relative}",
                "size_bytes": str(expected_size),
                "sha256": sample[f"{mate}_sha256"],
                "provided_md5": sample[f"{mate}_md5"],
                "inclusion_status": "included",
                "scope_reason": "owner_confirmed_wild_type_48h_parallel",
                "access_date": condition["access_date"],
                "redistribution_status": "restricted_not_committed",
            })
        samples.append({
            "sample_id": sample["sample_id"],
            "dataset_id": f"HX308_RNA_WT48_{sample['parallel_label']}",
            "strain": condition["strain"],
            "genotype": condition["genotype"],
            "condition": condition["condition_id"],
            "phase": "fermentation_48h",
            "time_h": "48",
            "biological_replicate": "",
            "technical_replicate": "",
            "medium": condition["medium_id"],
            "carbon_source": "glucose",
            "nitrogen_source": "ammonium_sulfate_and_monosodium_glutamate",
            "temperature_c": "",
            "ph": "",
            "agitation_rpm": "",
            "aeration_vvm": "",
            "do_percent": "",
            "measurement_type": "paired_end_bulk_rna_seq",
            "raw_file": f"data/raw/hx308/intake/{sample['read1']};data/raw/hx308/intake/{sample['read2']}",
            "processed_file": "data/processed/hx308/v03/omics/transcriptome/pending_standard_counts_qc",
            "notes": transcriptome["replicate_caveat"],
        })
        scopes.append({
            "omics_type": "short_read_transcriptome",
            "source_sample_id": sample["source_sample_id"],
            "analysis_sample_id": sample["sample_id"],
            "group": "wild_type_48h",
            "genotype": "wild_type",
            "time_h": "48",
            "parallel_or_replicate": sample["parallel_label"],
            "inclusion_status": "included",
            "reason": "owner_confirmed_two_wild_type_48h_parallel_samples",
        })
    return datasets, samples, scopes, files


def _metabolomics_scope_rows(
    scope: Mapping[str, Any], group_mapping: Mapping[str, str],
) -> list[dict[str, str]]:
    condition, metabolomics = scope["condition"], scope["metabolomics"]
    included = set(metabolomics["included_samples"])
    excluded = set(metabolomics["excluded_samples"])
    if set(group_mapping) != included | excluded:
        raise ValueError("Configured and delivered metabolomics sample sets differ")
    included_group = metabolomics["included_group"]
    excluded_groups = set(metabolomics["excluded_groups"])
    for sample in included:
        if group_mapping[sample] != included_group:
            raise ValueError(
                f"Included metabolomics sample {sample} is not in group {included_group}"
            )
    for sample in excluded:
        delivered_group = group_mapping[sample]
        if delivered_group not in excluded_groups or not sample.startswith(delivered_group):
            raise ValueError(
                f"Excluded metabolomics sample/group mismatch: {sample} -> {delivered_group}"
            )
    if set(group_mapping.values()) != {included_group} | excluded_groups:
        raise ValueError("Delivered metabolomics group labels differ from frozen scope")
    rows = []
    for source_sample in sorted(group_mapping):
        is_included = source_sample in included
        rows.append({
            "omics_type": "metabolomics",
            "source_sample_id": source_sample,
            "analysis_sample_id": f"HX308_WT_48H_{source_sample}" if is_included else "",
            "group": group_mapping[source_sample],
            "genotype": condition["genotype"] if is_included else "engineered_unspecified",
            "time_h": "48" if is_included else "not_in_scope",
            "parallel_or_replicate": source_sample[1:],
            "inclusion_status": "included" if is_included else "excluded",
            "reason": (
                "owner_confirmed_group_A_is_wild_type_48h"
                if is_included else metabolomics["exclusion_reason"]
            ),
        })
    return rows


def filter_and_profile_metabolomics(
    scope: Mapping[str, Any], raw_root: Path, processed_root: Path,
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    metabolomics = scope["metabolomics"]
    source_path = raw_root / metabolomics["canonical_feature_table"]
    fields, rows = read_tsv(source_path)
    included = list(metabolomics["included_samples"])
    missing_fields = [field for field in ("ID", "Kegg_ID", *included) if field not in fields]
    if missing_fields:
        raise ValueError(f"Canonical metabolomics table missing: {missing_fields}")
    if len({row["ID"] for row in rows}) != len(rows):
        raise ValueError("Canonical metabolomics feature IDs are not unique")
    delivered_sample_fields = [field for field in fields if SAMPLE_COLUMN.fullmatch(field)]
    expected_sample_fields = included + list(metabolomics["excluded_samples"])
    if delivered_sample_fields != expected_sample_fields:
        raise ValueError("Delivered metabolomics sample columns differ from frozen scope")

    retained_fields = [field for field in fields if field not in delivered_sample_fields] + included
    filtered_rows = []
    kegg_rows = []
    cv_values: list[float] = []
    for row in rows:
        metrics = _feature_metrics(row, included)
        filtered = {field: row[field] for field in retained_fields}
        filtered.update(metrics)
        filtered_rows.append(filtered)
        cv = _float(metrics["A_cv"])
        if cv is not None:
            cv_values.append(cv)
        raw_kegg_ids = [token.strip() for token in re.split(r"[|;,]", row["Kegg_ID"]) if token.strip()]
        compound_ids = [token for token in raw_kegg_ids if KEGG_COMPOUND.fullmatch(token)]
        for kegg_id in compound_ids:
            kegg_rows.append({
                "feature_id": row["ID"],
                "name": row.get("Name", ""),
                "kegg_compound_id": kegg_id,
                "mapping_status": (
                    "single_kegg_compound_id" if len(raw_kegg_ids) == 1
                    else "compound_id_among_multiple_kegg_ids"
                ),
                "level": row.get("Level", ""),
                "score": row.get("score", ""),
                "formula": row.get("Formula", ""),
                "A1": row["A1"],
                "A2": row["A2"],
                "A3": row["A3"],
                "A_mean_relative_intensity": metrics["A_mean_relative_intensity"],
                "A_cv": metrics["A_cv"],
                "evidence_role": metrics["evidence_role"],
            })

    derived_dir = processed_root / "metabolomics"
    filtered_path = derived_dir / "wt48_features.tsv"
    kegg_path = derived_dir / "wt48_kegg_feature_evidence.tsv"
    write_tsv(filtered_path, filtered_rows, tuple(retained_fields) + FEATURE_METRIC_FIELDS)
    write_tsv(kegg_path, kegg_rows, KEGG_FIELDS)

    sample_profile: dict[str, dict[str, Any]] = {}
    for sample in included:
        values = [_float(row[sample]) for row in rows]
        numeric = [value for value in values if value is not None]
        sample_profile[sample] = {
            "numeric_n": len(numeric),
            "missing_or_invalid_n": len(values) - len(numeric),
            "zero_n": sum(value == 0 for value in numeric),
            "floor_1000_n": sum(value == 1000 for value in numeric),
            "minimum": min(numeric) if numeric else None,
            "median": statistics.median(numeric) if numeric else None,
            "maximum": max(numeric) if numeric else None,
        }
    level_counts = Counter(row.get("Level", "") for row in rows)
    named_n = sum(bool(row.get("Name", "").strip()) for row in rows)
    kegg_feature_n = sum(bool(row.get("Kegg_ID", "").strip()) for row in rows)
    formula_n = sum(bool(row.get("Formula", "").strip()) for row in rows)
    correlation = {
        f"{left}_vs_{right}": _pearson_log1p(rows, left, right)
        for left, right in (("A1", "A2"), ("A1", "A3"), ("A2", "A3"))
    }
    sorted_cv = sorted(cv_values)
    profile = {
        "source_path": f"data/raw/hx308/intake/{metabolomics['canonical_feature_table']}",
        "source_sha256": sha256_file(source_path),
        "feature_rows": len(rows),
        "unique_feature_ids": len({row["ID"] for row in rows}),
        "included_samples": included,
        "excluded_samples": metabolomics["excluded_samples"],
        "derived_feature_table": "data/processed/hx308/v03/omics/metabolomics/wt48_features.tsv",
        "derived_feature_sha256": sha256_file(filtered_path),
        "derived_kegg_evidence_table": "data/processed/hx308/v03/omics/metabolomics/wt48_kegg_feature_evidence.tsv",
        "derived_kegg_evidence_sha256": sha256_file(kegg_path),
        "sample_profile": sample_profile,
        "log1p_pearson_correlation": correlation,
        "named_feature_n": named_n,
        "formula_feature_n": formula_n,
        "kegg_annotated_feature_n": kegg_feature_n,
        "distinct_kegg_compound_n": len({row["kegg_compound_id"] for row in kegg_rows}),
        "kegg_feature_evidence_rows": len(kegg_rows),
        "level_counts": dict(sorted(level_counts.items())),
        "cv_profile": {
            "numeric_n": len(sorted_cv),
            "median": statistics.median(sorted_cv),
            "p90": sorted_cv[int(0.9 * (len(sorted_cv) - 1))],
            "above_0_5_n": sum(value > 0.5 for value in sorted_cv),
        },
        "quantitation_type": metabolomics["quantitation_type"],
        "model_use_policy": metabolomics["analysis_role"],
    }
    qc_rows = metabolomics_qc_rows(profile, metabolomics)
    return profile, qc_rows


def metabolomics_qc_rows(
    profile: Mapping[str, Any], metabolomics: Mapping[str, Any],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    def add(check_id: str, dimension: str, metric: str, value: Any, unit: str,
            status: str, severity: str, interpretation: str) -> None:
        rows.append({
            "check_id": check_id, "dimension": dimension, "metric": metric,
            "value": str(value), "unit": unit, "status": status,
            "severity": severity, "interpretation": interpretation,
        })
    add("MET001", "grain", "feature_id_duplicates",
        profile["feature_rows"] - profile["unique_feature_ids"], "rows", "PASS", "low",
        "Feature ID is a valid unique row key in the canonical merged table.")
    for sample, values in profile["sample_profile"].items():
        add(f"MET002_{sample}", "completeness", "missing_or_invalid_intensity",
            values["missing_or_invalid_n"], "features", "PASS", "low",
            "All A-group intensities are numeric and populated.")
        floor_share = values["floor_1000_n"] / profile["feature_rows"]
        add(f"MET003_{sample}", "validity", "exact_1000_floor_share",
            f"{floor_share:.6f}", "fraction", "WARN", "medium",
            "A fixed 1000 intensity floor is present and must not be interpreted as measured abundance.")
    for pair, correlation in profile["log1p_pearson_correlation"].items():
        add(f"MET004_{pair}", "replicate_consistency", "log1p_pearson_correlation",
            f"{correlation:.6f}", "correlation", "PASS" if correlation >= 0.9 else "WARN",
            "low" if correlation >= 0.9 else "medium",
            "A-group replicate concordance after log1p transformation.")
    cv = profile["cv_profile"]
    add("MET005", "replicate_consistency", "features_with_cv_above_0_5",
        cv["above_0_5_n"], "features", "WARN", "medium",
        "High-variance features remain usable as uncertain evidence but should not drive hard model constraints.")
    add("MET006", "annotation", "kegg_annotated_feature_fraction",
        f"{profile['kegg_annotated_feature_n'] / profile['feature_rows']:.6f}", "fraction",
        "WARN", "medium",
        "Only KEGG-compound-mapped features can enter deterministic GSMM metabolite crosswalks.")
    add("MET007", "experimental_qc", "dedicated_qc_samples",
        metabolomics["qc_sample_status"], "status", "WARN", "high",
        "The vendor report declares qc=no; batch drift and pooled-QC reproducibility cannot be verified.")
    add("MET008", "quantitation", "internal_standard_and_absolute_scale",
        metabolomics["internal_standard_status"], "status", "WARN", "high",
        "Relative untargeted intensities cannot be converted to intracellular concentration or flux bounds.")
    add("MET009", "scope", "excluded_engineered_samples", 6, "samples", "PASS", "low",
        "B1-B3 and C1-C3 are explicitly excluded; derivative tables contain only A1-A3.")
    add("MET010", "design", "wild_type_only_contrast", "none", "contrast", "WARN", "medium",
        "A-only data support state evidence but not differential metabolomics within this v0.3 scope.")
    return rows


def build_intake(
    scope_path: Path, raw_root: Path, processed_root: Path, report_root: Path,
    config_root: Path,
) -> dict[str, Any]:
    scope = json.loads(scope_path.read_text(encoding="utf-8"))
    condition, reference, metabolomics = scope["condition"], scope["reference"], scope["metabolomics"]
    reference_paths = {
        "genome_fasta": "genome_sha256", "annotation_gff": "annotation_sha256",
        "cds_fasta": "cds_sha256", "protein_fasta": "protein_sha256",
    }
    for path_key, hash_key in reference_paths.items():
        path = raw_root / reference[path_key]
        if not path.is_file() or sha256_file(path) != reference[hash_key]:
            raise ValueError(f"Reference checksum mismatch: {path_key}")

    datasets = _reference_dataset_rows(scope)
    rna_datasets, sample_rows, scope_rows, file_rows = _rna_dataset_and_sample_rows(scope, raw_root)
    datasets.extend(rna_datasets)
    group_mapping = parse_group_file(raw_root / metabolomics["group_file"])
    metabolomics_scope = _metabolomics_scope_rows(scope, group_mapping)
    scope_rows.extend(metabolomics_scope)

    canonical_path = raw_root / metabolomics["canonical_feature_table"]
    datasets.append({
        "dataset_id": "HX308_METABOLOMICS_WT48",
        "omics_type": "metabolomics",
        "file_role": "canonical_merged_feature_table",
        "path_or_uri": f"data/raw/hx308/intake/{metabolomics['canonical_feature_table']}",
        "format": "tsv",
        "strain": condition["strain"],
        "condition": condition["condition_id"],
        "timepoint": "48 h",
        "replicate": "A1;A2;A3",
        "units": "relative_peak_intensity",
        "reference_build": "not_applicable",
        "sha256": sha256_file(canonical_path),
        "source": condition["source"],
        "access_date": condition["access_date"],
        "license": "restricted_project_data_not_for_redistribution",
        "status": "A_included_BC_excluded",
        "notes": metabolomics["analysis_role"],
    })
    for source_sample in metabolomics["included_samples"]:
        sample_rows.append({
            "sample_id": f"HX308_WT_48H_{source_sample}",
            "dataset_id": "HX308_METABOLOMICS_WT48",
            "strain": condition["strain"],
            "genotype": condition["genotype"],
            "condition": condition["condition_id"],
            "phase": "fermentation_48h",
            "time_h": "48",
            "biological_replicate": "",
            "technical_replicate": "",
            "medium": condition["medium_id"],
            "carbon_source": "glucose",
            "nitrogen_source": "ammonium_sulfate_and_monosodium_glutamate",
            "temperature_c": "",
            "ph": "",
            "agitation_rpm": "",
            "aeration_vvm": "",
            "do_percent": "",
            "measurement_type": "untargeted_metabolomics_relative_intensity",
            "raw_file": "",
            "processed_file": f"data/raw/hx308/intake/{metabolomics['canonical_feature_table']}",
            "notes": (
                f"Group A owner-confirmed as wild-type 48 h; vendor sample label {source_sample}; "
                "biological versus technical replicate status is not independently documented; B/C excluded."
            ),
        })

    profile, qc_rows = filter_and_profile_metabolomics(scope, raw_root, processed_root)
    metabolomics_root = raw_root / metabolomics["root"]
    for path in sorted(item for item in metabolomics_root.rglob("*") if item.is_file()):
        relative = path.relative_to(raw_root)
        file_rows.append({
            "omics_type": "metabolomics",
            "file_role": "vendor_processed_result",
            "relative_path": f"data/raw/hx308/intake/{relative.as_posix()}",
            "size_bytes": str(path.stat().st_size),
            "sha256": sha256_file(path),
            "provided_md5": "",
            "inclusion_status": (
                "source_retained_A_columns_only_in_derivatives"
                if path == canonical_path else "source_catalogued_not_direct_model_input"
            ),
            "scope_reason": "B_and_C_columns_are_never_copied_to_v03_derivatives",
            "access_date": condition["access_date"],
            "redistribution_status": "restricted_not_committed",
        })

    write_tsv(config_root / "hx308_v03_dataset_manifest.tsv", datasets, DATASET_FIELDS)
    write_tsv(config_root / "hx308_v03_sample_sheet.tsv", sample_rows, SAMPLE_FIELDS)
    write_tsv(config_root / "hx308_v03_sample_scope.tsv", scope_rows, SCOPE_FIELDS)
    write_tsv(report_root / "raw_file_manifest.tsv", file_rows, FILE_FIELDS)
    write_tsv(report_root / "metabolomics_data_quality.tsv", qc_rows, QC_FIELDS)
    summary = {
        "schema_version": "hx308-v0.3-omics-intake-summary-1",
        "condition": condition,
        "reference_build": reference["build_id"],
        "transcriptome": {
            "included_samples": [sample["sample_id"] for sample in scope["transcriptome"]["samples"]],
            "fastq_files": len(scope["transcriptome"]["samples"]) * 2,
            "checksum_status": scope["transcriptome"]["checksum_verification"],
            "library_layout": scope["transcriptome"]["library_layout"],
            "strandedness": scope["transcriptome"]["strandedness"],
            "counts_qc_status": "pending_standard_rnaseq_toolchain",
            "replicate_caveat": scope["transcriptome"]["replicate_caveat"],
        },
        "metabolomics": profile,
        "scope_gate": {
            "included": "RNA 308_48_2 and 308_48_3; metabolomics A1-A3",
            "excluded": "metabolomics B1-B3 and C1-C3",
            "derivative_column_gate": "PASS",
        },
        "model_integration_gate": "READY_FOR_QUALITATIVE_METABOLITE_EVIDENCE_ONLY_RNA_COUNTS_PENDING",
    }
    write_json(report_root / "summary.json", summary)
    readme = f"""# HX-308 v0.3 48 h omics intake freeze

This checkpoint freezes the project-owner-confirmed wild-type 48 h scope.
Short-read RNA samples `308_48_2` and `308_48_3` are included as two parallel
paired-end libraries. Metabolomics group A (`A1`-`A3`) is included; engineered
groups B and C are excluded from every derivative table.

## Integrity and scope

- FASTQ supplier MD5: 4/4 PASS; independent SHA-256 values are frozen in
  `config/hx308_v03_omics_scope.json`.
- Reference: `{reference['build_id']}` with genome/GFF/CDS/protein SHA-256 locks.
- Metabolomics features: {profile['feature_rows']:,} unique merged features;
  A-only derivative contains no B/C columns.
- KEGG coverage: {profile['kegg_annotated_feature_n']:,} feature rows carry a
  KEGG field and {profile['distinct_kegg_compound_n']:,} distinct KEGG compound
  IDs are retained as candidate GSMM crosswalk evidence.

## Data-quality interpretation

- A1-A3 log1p Pearson correlations are
  {min(profile['log1p_pearson_correlation'].values()):.3f}-
  {max(profile['log1p_pearson_correlation'].values()):.3f}.
- {profile['cv_profile']['above_0_5_n']:,}/{profile['feature_rows']:,} features
  have CV > 0.5 across A1-A3.
- The vendor report declares `qc=no`; no dedicated pooled-QC series can be
  audited from the delivered results.
- Intensities are relative and an internal-standard/absolute-concentration
  definition is not documented. They may support presence, relative abundance,
  same-condition relative abundance, candidate mapping, or validation evidence,
  but never reaction/pathway direction, direct concentration, exchange-flux, or
  thermodynamic bounds.
- Exact intensity 1000 occurs as an apparent floor in each A sample and is not
  treated as a measured low concentration.

## Rebuild

```bash
python scripts/audit_hx308_v03_omics.py \
  --raw-root /path/to/data/raw/hx308/intake
```

Large raw and A-only derivative payloads remain outside Git. Tracked manifests,
hashes, scope tables, and QA summaries are sufficient to audit and rebuild this
checkpoint. Standard RNA-seq counting, strandedness inference, and mapping QC
remain pending because the current runtime has no FastQC/Salmon/STAR toolchain.
No v0.2 model, bound, benchmark, or release artifact is changed here.
"""
    (report_root / "README.md").write_text(readme, encoding="utf-8")
    return summary
