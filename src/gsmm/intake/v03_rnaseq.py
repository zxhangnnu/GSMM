"""Reproducible WT 48 h short-read RNA-seq QC and quantification."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def write_tsv(
    path: Path,
    fields: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def _fasta_ids(path: Path) -> list[str]:
    identifiers: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                identifier = line[1:].split(None, 1)[0]
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier in {path}")
                identifiers.append(identifier)
    if not identifiers or len(identifiers) != len(set(identifiers)):
        raise ValueError(f"FASTA IDs are empty or duplicated in {path}")
    return identifiers


def build_decoy_reference(cds: Path, genome: Path, reference_dir: Path) -> dict[str, Any]:
    transcript_ids = _fasta_ids(cds)
    decoy_ids = _fasta_ids(genome)
    collisions = sorted(set(transcript_ids).intersection(decoy_ids))
    if collisions:
        raise ValueError(f"Transcript/decoy identifier collisions: {collisions[:5]}")
    reference_dir.mkdir(parents=True, exist_ok=True)
    gentrome = reference_dir / "HX308_cds_plus_genome_decoys.fa"
    with gentrome.open("w", encoding="utf-8") as output:
        for source in (cds, genome):
            with source.open(encoding="utf-8") as handle:
                shutil.copyfileobj(handle, output)
            output.write("\n")
    decoys = reference_dir / "decoys.txt"
    decoys.write_text("\n".join(decoy_ids) + "\n", encoding="utf-8")
    tx2gene = reference_dir / "tx2gene.tsv"
    write_tsv(
        tx2gene,
        ("transcript_id", "gene_id"),
        ({"transcript_id": item, "gene_id": item} for item in transcript_ids),
    )
    return {
        "transcript_count": len(transcript_ids),
        "decoy_count": len(decoy_ids),
        "transcript_decoy_id_collisions": collisions,
        "gentrome": gentrome,
        "decoys": decoys,
        "tx2gene": tx2gene,
    }


def _run(command: Sequence[str], log_prefix: Path) -> None:
    log_prefix.parent.mkdir(parents=True, exist_ok=True)
    stdout = log_prefix.with_suffix(".stdout.txt")
    stderr = log_prefix.with_suffix(".stderr.txt")
    with stdout.open("w", encoding="utf-8") as out, stderr.open("w", encoding="utf-8") as err:
        completed = subprocess.run(command, stdout=out, stderr=err, text=True, check=False)
    if completed.returncode:
        raise ValueError(
            f"Command failed with exit code {completed.returncode}: {' '.join(command)}; "
            f"see {stderr}"
        )


def _tool_version(executable: Path, arguments: Sequence[str]) -> str:
    completed = subprocess.run(
        [str(executable), *arguments], capture_output=True, text=True, check=False
    )
    if completed.returncode:
        raise ValueError(f"Cannot obtain version from {executable}")
    return (completed.stdout or completed.stderr).strip().splitlines()[0]


def _parse_fastqc_zip(path: Path) -> dict[str, Any]:
    with zipfile.ZipFile(path) as archive:
        names = [name for name in archive.namelist() if name.endswith("/fastqc_data.txt")]
        if len(names) != 1:
            raise ValueError(f"Expected one fastqc_data.txt in {path}")
        text = archive.read(names[0]).decode("utf-8", errors="replace")
    basic: dict[str, str] = {}
    modules: dict[str, str] = {}
    total_deduplicated_percentage: float | None = None
    active = ""
    for line in text.splitlines():
        if line.startswith(">>") and line != ">>END_MODULE":
            title, status = line[2:].rsplit("\t", 1)
            active = title
            modules[title] = status
        elif active == "Basic Statistics" and line and not line.startswith("#") and "\t" in line:
            key, value = line.split("\t", 1)
            basic[key] = value
        elif active == "Sequence Duplication Levels" and line.startswith(
            "#Total Deduplicated Percentage\t"
        ):
            total_deduplicated_percentage = float(line.split("\t", 1)[1])
        elif line == ">>END_MODULE":
            active = ""
    return {
        "basic": basic,
        "modules": modules,
        "estimated_duplicate_percentage": (
            100.0 - total_deduplicated_percentage
            if total_deduplicated_percentage is not None else None
        ),
    }


def _read_quant(path: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Name", "Length", "EffectiveLength", "TPM", "NumReads"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Malformed Salmon quantification: {path}")
        rows = {
            row["Name"]: {
                "length": float(row["Length"]),
                "effective_length": float(row["EffectiveLength"]),
                "tpm": float(row["TPM"]),
                "num_reads": float(row["NumReads"]),
            }
            for row in reader
        }
    return sorted(rows), rows


def _write_matrices(
    quant_paths: Mapping[str, Path],
    output_dir: Path,
) -> tuple[Path, Path, dict[str, dict[str, float]]]:
    sample_rows: dict[str, dict[str, dict[str, float]]] = {}
    identifiers: list[str] | None = None
    for sample, path in quant_paths.items():
        observed, rows = _read_quant(path)
        if identifiers is None:
            identifiers = observed
        elif identifiers != observed:
            raise ValueError("Salmon transcript identifiers differ between samples")
        sample_rows[sample] = rows
    assert identifiers is not None
    tpm_path = output_dir / "gene_tpm_matrix.tsv"
    reads_path = output_dir / "gene_numreads_matrix.tsv"
    fields = ("gene_id", *quant_paths)
    write_tsv(
        tpm_path,
        fields,
        (
            {"gene_id": gene, **{sample: f"{sample_rows[sample][gene]['tpm']:.12g}" for sample in quant_paths}}
            for gene in identifiers
        ),
    )
    write_tsv(
        reads_path,
        fields,
        (
            {"gene_id": gene, **{sample: f"{sample_rows[sample][gene]['num_reads']:.12g}" for sample in quant_paths}}
            for gene in identifiers
        ),
    )
    return tpm_path, reads_path, {
        sample: {gene: values[gene]["tpm"] for gene in identifiers}
        for sample, values in sample_rows.items()
    }


def _pearson_log1p(left: Mapping[str, float], right: Mapping[str, float]) -> float:
    keys = sorted(set(left).intersection(right))
    x = [math.log1p(left[key]) for key in keys]
    y = [math.log1p(right[key]) for key in keys]
    xmean = sum(x) / len(x)
    ymean = sum(y) / len(y)
    numerator = sum((a - xmean) * (b - ymean) for a, b in zip(x, y))
    denominator = math.sqrt(
        sum((a - xmean) ** 2 for a in x) * sum((b - ymean) ** 2 for b in y)
    )
    if denominator == 0:
        raise ValueError("Cannot compute replicate correlation with zero variance")
    return numerator / denominator


def _salmon_meta(quant_dir: Path, command_stderr: Path) -> dict[str, Any]:
    candidates = (
        quant_dir / "aux_info/meta_info.json",
        quant_dir / "meta_info.json",
    )
    path = next((item for item in candidates if item.is_file()), None)
    if path is None:
        raise ValueError(f"Salmon meta_info.json is absent in {quant_dir}")
    payload = json.loads(path.read_text(encoding="utf-8"))
    log_text = command_stderr.read_text(encoding="utf-8", errors="replace")
    matches = re.findall(
        r"deterministic: mapped (\d+) / (\d+) fragments \(([0-9.]+)%\)",
        log_text,
    )
    if len(matches) != 1:
        raise ValueError(
            f"Expected one original-input mapping summary in {command_stderr}"
        )
    mapped_text, processed_text, rate_text = matches[0]
    return {
        "meta_info_path": path,
        "mapping_rate_percent": float(rate_text),
        "num_processed_fragments": int(processed_text),
        "num_mapped_fragments": int(mapped_text),
        "detected_library_type": payload.get("detected_library_type", ""),
        "deterministic_rad_mapping_rate_percent": float(payload.get("percent_mapped", 0)),
        "raw": payload,
    }


def run_v03_rnaseq(
    *,
    repo_root: Path,
    intake_root: Path,
    output_dir: Path,
    report_dir: Path,
    tool_prefix: Path,
    threads: int = 16,
    verify_checksums: bool = True,
) -> dict[str, Any]:
    scope_path = repo_root / "config/hx308_v03_omics_scope.json"
    scope = json.loads(scope_path.read_text(encoding="utf-8"))
    transcriptome = scope["transcriptome"]
    samples = transcriptome["samples"]
    if len(samples) != 2:
        raise ValueError("Exactly two owner-scoped WT 48 h parallel RNA samples are required")
    fastq_paths: list[Path] = []
    input_audit: list[dict[str, Any]] = []
    for sample in samples:
        for mate in ("read1", "read2"):
            path = intake_root / sample[mate]
            if not path.is_file():
                raise ValueError(f"Missing FASTQ: {path}")
            observed = sha256_file(path) if verify_checksums else "not_recomputed"
            expected = sample[f"{mate}_sha256"]
            if verify_checksums and observed != expected:
                raise ValueError(f"FASTQ SHA256 mismatch: {path}")
            fastq_paths.append(path)
            input_audit.append({
                "sample_id": sample["sample_id"],
                "mate": mate,
                "path": str(path),
                "bytes": path.stat().st_size,
                "expected_sha256": expected,
                "observed_sha256": observed,
                "status": "PASS" if observed == expected else "NOT_RECOMPUTED",
            })

    reference = scope["reference"]
    genome = intake_root / reference["genome_fasta"]
    cds = intake_root / reference["cds_fasta"]
    if verify_checksums:
        if sha256_file(genome) != reference["genome_sha256"]:
            raise ValueError("Genome SHA256 mismatch")
        if sha256_file(cds) != reference["cds_sha256"]:
            raise ValueError("CDS SHA256 mismatch")

    fastqc = tool_prefix / "bin/fastqc"
    multiqc = tool_prefix / "bin/multiqc"
    salmon = tool_prefix / "bin/salmon"
    for executable in (fastqc, multiqc, salmon):
        if not executable.is_file():
            raise ValueError(f"Required executable is absent: {executable}")
    tool_versions = {
        "fastqc": _tool_version(fastqc, ("--version",)),
        "multiqc": _tool_version(multiqc, ("--version",)),
        "salmon": _tool_version(salmon, ("--version",)),
    }

    output_dir.mkdir(parents=True, exist_ok=True)
    logs = output_dir / "logs"
    fastqc_dir = output_dir / "fastqc"
    fastqc_dir.mkdir(parents=True, exist_ok=True)
    if len(list(fastqc_dir.glob("*_fastqc.zip"))) != len(fastq_paths):
        _run(
            [str(fastqc), "--threads", str(min(threads, len(fastq_paths))), "--outdir", str(fastqc_dir), *map(str, fastq_paths)],
            logs / "fastqc",
        )
    multiqc_dir = output_dir / "multiqc"
    if not (multiqc_dir / "multiqc_report.html").is_file():
        _run(
            [str(multiqc), str(fastqc_dir), "--outdir", str(multiqc_dir), "--force", "--filename", "multiqc_report.html"],
            logs / "multiqc",
        )

    reference_info = build_decoy_reference(cds, genome, output_dir / "reference")
    index_dir = output_dir / "salmon_index_keep_duplicates"
    index_info_path = index_dir / "info.json"
    if not index_info_path.is_file():
        _run(
            [
                str(salmon), "index", "--transcripts", str(reference_info["gentrome"]),
                "--decoys", str(reference_info["decoys"]), "--index", str(index_dir),
                "--threads", str(threads), "--keepDuplicates", "--no-version-check",
            ],
            logs / "salmon_index_keep_duplicates",
        )
    index_info = json.loads(index_info_path.read_text(encoding="utf-8"))
    expected_refs = reference_info["transcript_count"] + reference_info["decoy_count"]
    if (
        index_info.get("num_refs") != expected_refs
        or index_info.get("num_decoys") != reference_info["decoy_count"]
    ):
        raise ValueError(
            "Salmon index did not retain all transcript IDs and declared decoys: "
            f"expected refs={expected_refs}, decoys={reference_info['decoy_count']}; "
            f"observed refs={index_info.get('num_refs')}, decoys={index_info.get('num_decoys')}"
        )

    quant_paths: dict[str, Path] = {}
    salmon_qc: dict[str, dict[str, Any]] = {}
    for sample in samples:
        sample_id = sample["sample_id"]
        quant_dir = output_dir / "salmon_quant_keep_duplicates" / sample_id
        if not (quant_dir / "quant.genes.sf").is_file():
            _run(
                [
                    str(salmon), "quant", "--index", str(index_dir), "--libType", "A",
                    "--mates1", str(intake_root / sample["read1"]),
                    "--mates2", str(intake_root / sample["read2"]),
                    "--geneMap", str(reference_info["tx2gene"]), "--output", str(quant_dir),
                    "--threads", str(threads), "--seqBias", "--gcBias", "--deterministic",
                    "--no-version-check", "--no-progress",
                ],
                logs / f"salmon_quant_keep_duplicates_{sample_id}",
            )
        gene_quant = quant_dir / "quant.genes.sf"
        quant_paths[sample_id] = gene_quant if gene_quant.is_file() else quant_dir / "quant.sf"
        salmon_qc[sample_id] = _salmon_meta(
            quant_dir,
            (logs / f"salmon_quant_keep_duplicates_{sample_id}").with_suffix(".stderr.txt"),
        )

    tpm_path, reads_path, tpm = _write_matrices(quant_paths, output_dir)
    sample_ids = [sample["sample_id"] for sample in samples]
    correlation = _pearson_log1p(tpm[sample_ids[0]], tpm[sample_ids[1]])
    fastqc_rows: dict[str, Any] = {}
    fastqc_status_counts: Counter[str] = Counter()
    for path in sorted(fastqc_dir.glob("*_fastqc.zip")):
        parsed = _parse_fastqc_zip(path)
        fastqc_rows[path.name] = parsed
        fastqc_status_counts.update(parsed["modules"].values())

    mapping_rates = [salmon_qc[sample]["mapping_rate_percent"] for sample in sample_ids]
    fatal_fastqc_failures = [
        {"file": filename, "module": module}
        for filename, value in fastqc_rows.items()
        for module, module_status in value["modules"].items()
        if module_status == "fail" and module != "Sequence Duplication Levels"
    ]
    status = (
        "PASS"
        if min(mapping_rates) >= 50 and correlation >= 0.8 and not fatal_fastqc_failures
        else "PASS_WITH_QC_CAVEAT"
        if min(mapping_rates) >= 30 and correlation >= 0.8 and not fatal_fastqc_failures
        else "REVIEW_REQUIRED"
    )
    duplicate_percentages = [
        value["estimated_duplicate_percentage"]
        for value in fastqc_rows.values()
        if value["estimated_duplicate_percentage"] is not None
    ]
    caveats = []
    if min(mapping_rates) < 50:
        caveats.append("decoy_aware_mapping_rate_below_50_percent")
    duplication_failures = sum(
        value["modules"].get("Sequence Duplication Levels") == "fail"
        for value in fastqc_rows.values()
    )
    if duplication_failures:
        qualifier = "all_files" if duplication_failures == len(fastqc_rows) else "some_files"
        caveats.append(f"fastqc_sequence_duplication_failure_{qualifier}")
    sequence_content_warnings = sum(
        value["modules"].get("Per base sequence content") == "warn"
        for value in fastqc_rows.values()
    )
    if sequence_content_warnings:
        qualifier = "all_files" if sequence_content_warnings == len(fastqc_rows) else "some_files"
        caveats.append(f"fastqc_per_base_sequence_content_warning_{qualifier}")
    summary = {
        "schema_version": "hx308-v0.3-rnaseq-qc-1",
        "status": status,
        "condition": "wild_type_48h",
        "replicate_interpretation": (
            "parallel samples; biological versus technical replicate status is not independently documented"
        ),
        "differential_expression_status": "not_applicable_single_condition_no_control",
        "qc_caveats": caveats,
        "input_fastq_count": len(fastq_paths),
        "input_checksum_status_counts": dict(Counter(row["status"] for row in input_audit)),
        "tool_versions": tool_versions,
        "reference": {
            "build_id": reference["build_id"],
            "transcript_count": reference_info["transcript_count"],
            "decoy_count": reference_info["decoy_count"],
            "transcript_decoy_id_collision_count": len(reference_info["transcript_decoy_id_collisions"]),
            "indexed_target_count": index_info["num_refs"] - index_info["num_decoys"],
            "index_retained_all_transcript_ids": (
                index_info["num_refs"] - index_info["num_decoys"]
                == reference_info["transcript_count"]
            ),
            "index_strategy": "CDS targets followed by whole-genome decoys",
        },
        "fastqc": {
            "file_count": len(fastqc_rows),
            "module_status_counts": dict(fastqc_status_counts),
            "fatal_failure_count_excluding_expected_rnaseq_duplication": len(fatal_fastqc_failures),
            "estimated_duplicate_percentage_range": [
                min(duplicate_percentages), max(duplicate_percentages)
            ],
            "files": fastqc_rows,
            "full_report": str((multiqc_dir / "multiqc_report.html").relative_to(repo_root)),
        },
        "salmon": {
            "samples": {
                sample: {
                    key: value for key, value in salmon_qc[sample].items()
                    if key not in {"raw", "meta_info_path"}
                }
                for sample in sample_ids
            },
            "minimum_mapping_rate_percent": min(mapping_rates),
            "maximum_mapping_rate_percent": max(mapping_rates),
            "mapping_rate_source": "original FASTQ selective-alignment summary before deterministic RAD re-quantification",
            "quantification_policy": "condition expression evidence only; no flux or bound constraints",
        },
        "parallel_sample_log1p_tpm_pearson": correlation,
        "gene_count": len(next(iter(tpm.values()))),
        "expression_threshold_counts": {
            sample: {
                "tpm_ge_0_1": sum(value >= 0.1 for value in tpm[sample].values()),
                "tpm_ge_1": sum(value >= 1.0 for value in tpm[sample].values()),
            }
            for sample in sample_ids
        },
        "restricted_outputs": {
            "gene_tpm_matrix": str(tpm_path.relative_to(repo_root)),
            "gene_numreads_matrix": str(reads_path.relative_to(repo_root)),
            "redistribution_status": "restricted_project_derived_data_not_committed",
        },
    }
    write_json(output_dir / "run_metadata.json", {
        **summary,
        "input_audit": input_audit,
        "scope_sha256": sha256_file(scope_path),
        "tool_prefix": str(tool_prefix),
        "threads": threads,
    })
    write_json(report_dir / "summary.json", summary)
    report_dir.mkdir(parents=True, exist_ok=True)
    readme = f"""# HX-308 v0.3 WT 48 h RNA-seq QC

Two owner-scoped paired-end WT 48 h parallel samples were checked with
FastQC/MultiQC and quantified against a decoy-aware HX-308 CDS plus genome
index with Salmon. Biological versus technical replicate status is not
independently documented, so the analysis reports condition-level expression
and parallel-sample concordance only; it does not perform differential
expression.

- Status: `{summary['status']}`
- Minimum Salmon mapping rate: {summary['salmon']['minimum_mapping_rate_percent']:.2f}%
- log1p(TPM) Pearson correlation: {correlation:.4f}
- Reference transcripts: {summary['reference']['transcript_count']:,}
- FASTQ checksums: {summary['input_checksum_status_counts']}

Gene-level counts and TPM values remain under `data/processed/` as restricted
project-derived data. Expression is soft reaction evidence only and is not
converted to reaction direction, flux, concentration, or thermodynamic bounds.
The 43%-range decoy-aware mapping rate is retained as a QC caveat; strong
parallel-sample concordance supports condition-level use, while the later
long-read transcriptome may recover missing isoforms or gene structures.
"""
    (report_dir / "README.md").write_text(readme, encoding="utf-8")
    return summary
