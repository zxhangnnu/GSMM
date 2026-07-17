"""Parse and audit HX-308 protein localization and membrane predictions."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable


FASTA_ALPHABET = set("ABCDEFGHIKLMNPQRSTVWXYZOUJ")
WOLF_COMPARTMENTS = {
    "cyto": "cytosol",
    "nucl": "nucleus",
    "mito": "mitochondrion",
    "pero": "peroxisome",
    "E.R.": "endoplasmic_reticulum",
    "plas": "plasma_membrane",
    "extr": "extracellular",
    "golg": "golgi",
    "vacu": "vacuole",
    "lyso": "lysosome",
    "cysk": "cytoskeleton",
}

LIPID_ANNOTATION_COLUMNS = (
    "GO:BiologicalProcess",
    "GO:CellularComponent",
    "GO:MolecularFunction",
    "KEGG_Ortholog",
    "KOG_Annotation",
    "NR_Annotation",
    "Swissprot_Annotation",
)

LIPID_CATEGORY_PATTERNS = {
    "pufa_synthase": re.compile(r"polyunsaturated fatty acid synthase|\bpufas?[- ]?[abc]\b", re.I),
    "fatty_acid_synthase": re.compile(
        r"\bfatty acid synthase\b|animal-type fatty acid synthase|\bfatty acid biosynthetic process\b",
        re.I,
    ),
    "elongase_desaturase": re.compile(
        r"fatty (?:acid|acyl-coa) elongase|polyunsaturated fatty acid specific elongation|"
        r"\bdesaturase\b|desaturation|fatty acid elongation",
        re.I,
    ),
    "lipid_synthesis": re.compile(
        r"lipid biosynthetic process|fatty acid biosynthetic process|\bfatty acid synthase\b|"
        r"glycerolipid biosynth|phospholipid biosynth|triacylglycerol biosynth|"
        r"diacylglycerol acyltransferase|phosphatid\w* synthase|\bacyltransferase\b",
        re.I,
    ),
    "lipid_degradation": re.compile(
        r"lipid catabolic process|fatty acid catabolic process|\blipase\b|phospholipase|"
        r"lysophospholipase|fatty acid beta-oxidation|acyl-coa oxidase|"
        r"multifunctional beta-oxidation",
        re.I,
    ),
    "glycerolipid_phospholipid": re.compile(
        r"diacylglycerol|triacylglycerol|glycerolipid|glycerophospholipid|phospholipid|"
        r"lysophosphatid|phosphatidyl|acylglycerol|lipase|acyltransferase",
        re.I,
    ),
    "beta_oxidation": re.compile(
        r"fatty acid beta-oxidation|acyl-coa oxidase|acyl-coa dehydrogenase|"
        r"enoyl-coa (?:hydratase|isomerase)|hydroxyacyl-coa dehydrogenase|"
        r"ketoacyl-coa thiolase|3-oxoacyl coa thiolase|multifunctional beta-oxidation|"
        r"peroxisomal bifunctional enzyme|dienoyl-coa reductase",
        re.I,
    ),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_fasta(path: Path) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    header = ""
    chunks: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append(_fasta_record(header, chunks))
                header = line[1:].strip()
                chunks = []
            elif not header:
                raise ValueError(f"Sequence before FASTA header at line {line_number}")
            else:
                chunks.append(line)
    if header:
        records.append(_fasta_record(header, chunks))
    ids = [record["gene_id"] for record in records]
    if len(ids) != len(set(ids)):
        duplicates = sorted(gene_id for gene_id, count in Counter(ids).items() if count > 1)
        raise ValueError(f"Duplicate FASTA IDs: {duplicates[:10]}")
    return records


def _fasta_record(header: str, chunks: list[str]) -> dict[str, str]:
    sequence = "".join(chunks).upper().removesuffix("*")
    if not sequence:
        raise ValueError(f"Empty FASTA sequence: {header}")
    invalid = sorted(set(sequence) - FASTA_ALPHABET)
    if invalid:
        raise ValueError(f"Invalid residues {invalid} in {header.split()[0]}")
    return {
        "gene_id": header.split()[0],
        "description": header,
        "sequence": sequence,
    }


def write_sanitized_and_chunked_fasta(
    records: list[dict[str, str]],
    sanitized_path: Path,
    chunked_path: Path,
    chunk_map_path: Path,
    *,
    max_chunk_length: int = 4000,
    overlap: int = 400,
) -> list[dict[str, str]]:
    if overlap < 0 or overlap >= max_chunk_length:
        raise ValueError("overlap must be non-negative and smaller than max_chunk_length")
    sanitized_path.parent.mkdir(parents=True, exist_ok=True)
    chunked_path.parent.mkdir(parents=True, exist_ok=True)
    chunk_map_path.parent.mkdir(parents=True, exist_ok=True)
    chunk_rows: list[dict[str, str]] = []
    with sanitized_path.open("w", encoding="utf-8") as clean, chunked_path.open(
        "w", encoding="utf-8"
    ) as chunked:
        for record in records:
            gene_id = record["gene_id"]
            sequence = record["sequence"]
            clean.write(f">{gene_id}\n{_wrap_fasta_sequence(sequence)}\n")
            starts = [0]
            if len(sequence) > max_chunk_length:
                step = max_chunk_length - overlap
                starts = list(range(0, len(sequence), step))
                if starts[-1] + max_chunk_length >= len(sequence):
                    starts = starts[:-1]
                final_start = max(0, len(sequence) - max_chunk_length)
                if not starts or starts[-1] != final_start:
                    starts.append(final_start)
            for index, start in enumerate(starts, 1):
                end = min(len(sequence), start + max_chunk_length)
                chunk_id = gene_id if len(starts) == 1 else f"{gene_id}__chunk{index:03d}_{start + 1}_{end}"
                chunk_sequence = sequence[start:end]
                chunked.write(f">{chunk_id}\n{_wrap_fasta_sequence(chunk_sequence)}\n")
                chunk_rows.append({
                    "chunk_id": chunk_id,
                    "gene_id": gene_id,
                    "start_1based": str(start + 1),
                    "end_1based": str(end),
                    "protein_length": str(len(sequence)),
                    "chunked": str(len(starts) > 1).lower(),
                    "sequence_sha256": hashlib.sha256(chunk_sequence.encode()).hexdigest(),
                })
    write_tsv(chunk_rows, chunk_map_path)
    return chunk_rows


def parse_wolfpsort(path: Path) -> dict[str, dict[str, str]]:
    predictions: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            gene_id, separator, payload = line.partition(" ")
            if not separator or not payload:
                raise ValueError(f"Malformed WoLF PSORT output at line {line_number}: {line}")
            scores: list[tuple[str, float]] = []
            for item in payload.split(","):
                label, separator, score = item.strip().rpartition(" ")
                if not separator:
                    raise ValueError(f"Malformed WoLF score at line {line_number}: {item}")
                scores.append((label, float(score)))
            primary = scores[0][0]
            predictions[gene_id] = {
                "wolf_primary_raw": primary,
                "wolf_primary_compartment": map_wolf_compartment(primary),
                "wolf_primary_score": _format_number(scores[0][1]),
                "wolf_all_scores": ";".join(f"{label}:{_format_number(score)}" for label, score in scores),
            }
    return predictions


def write_wolf_fallback_chunks(
    records: list[dict[str, str]],
    missing_gene_ids: set[str],
    fasta_path: Path,
    map_path: Path,
    *,
    max_chunk_length: int = 4000,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with fasta_path.open("w", encoding="utf-8") as handle:
        for record in records:
            gene_id = record["gene_id"]
            if gene_id not in missing_gene_ids:
                continue
            sequence = record["sequence"]
            for index, start in enumerate(range(0, len(sequence), max_chunk_length), 1):
                end = min(len(sequence), start + max_chunk_length)
                chunk_id = f"{gene_id}__wolfchunk{index:03d}_{start + 1}_{end}"
                handle.write(f">{chunk_id}\n{_wrap_fasta_sequence(sequence[start:end])}\n")
                rows.append({
                    "chunk_id": chunk_id,
                    "gene_id": gene_id,
                    "start_1based": str(start + 1),
                    "end_1based": str(end),
                    "chunk_length": str(end - start),
                })
    if not rows:
        raise ValueError("No missing WoLF PSORT proteins require fallback chunking")
    write_tsv(rows, map_path)
    return rows


def merge_wolf_fallback(
    primary: dict[str, dict[str, str]],
    fallback_rows: list[dict[str, str]],
    fallback_predictions: dict[str, dict[str, str]],
) -> dict[str, dict[str, str]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in fallback_rows:
        grouped[row["gene_id"]].append(row)
    merged = {
        gene_id: {
            **prediction,
            "wolf_fallback_chunked": "false",
            "wolf_fallback_chunk_count": "1",
        }
        for gene_id, prediction in primary.items()
    }
    for gene_id, rows in grouped.items():
        weighted_scores: dict[str, float] = defaultdict(float)
        total_weight = 0
        for row in rows:
            chunk_id = row["chunk_id"]
            if chunk_id not in fallback_predictions:
                raise ValueError(f"Missing WoLF fallback prediction: {chunk_id}")
            weight = int(row["chunk_length"])
            total_weight += weight
            for item in fallback_predictions[chunk_id]["wolf_all_scores"].split(";"):
                label, score = item.rsplit(":", 1)
                weighted_scores[label] += float(score) * weight
        averaged = sorted(
            ((label, value / total_weight) for label, value in weighted_scores.items()),
            key=lambda item: (-item[1], item[0]),
        )
        primary_label, primary_score = averaged[0]
        merged[gene_id] = {
            "wolf_primary_raw": primary_label,
            "wolf_primary_compartment": map_wolf_compartment(primary_label),
            "wolf_primary_score": _format_number(primary_score),
            "wolf_all_scores": ";".join(
                f"{label}:{_format_number(score)}" for label, score in averaged
            ),
            "wolf_fallback_chunked": "true",
            "wolf_fallback_chunk_count": str(len(rows)),
        }
    return merged


def map_wolf_compartment(label: str) -> str:
    if label in WOLF_COMPARTMENTS:
        return WOLF_COMPARTMENTS[label]
    parts = label.split("_")
    return "|".join(WOLF_COMPARTMENTS.get(part, part) for part in parts)


def parse_tmbed(path: Path) -> dict[str, dict[str, str]]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(lines) % 3:
        raise ValueError(f"TMbed output has {len(lines)} nonblank lines, expected a multiple of 3")
    predictions: dict[str, dict[str, str]] = {}
    for index in range(0, len(lines), 3):
        header, sequence, labels = lines[index:index + 3]
        if not header.startswith(">"):
            raise ValueError(f"TMbed record does not start with >: {header}")
        chunk_id = header[1:].split()[0]
        if len(sequence) != len(labels):
            raise ValueError(f"TMbed sequence/label length mismatch for {chunk_id}")
        invalid = sorted(set(labels) - set("BbHhS."))
        if invalid:
            raise ValueError(f"Unexpected TMbed labels for {chunk_id}: {invalid}")
        predictions[chunk_id] = {"sequence": sequence, "labels": labels}
    return predictions


def split_fasta_balanced(
    records: list[dict[str, str]],
    output_directory: Path,
    *,
    batch_count: int,
) -> list[dict[str, str]]:
    if batch_count < 1:
        raise ValueError("batch_count must be positive")
    output_directory.mkdir(parents=True, exist_ok=True)
    batches: list[list[dict[str, str]]] = [[] for _ in range(batch_count)]
    amino_acids = [0] * batch_count
    for record in sorted(records, key=lambda item: (-len(item["sequence"]), item["gene_id"])):
        batch_index = min(range(batch_count), key=lambda index: (amino_acids[index], index))
        batches[batch_index].append(record)
        amino_acids[batch_index] += len(record["sequence"])
    rows: list[dict[str, str]] = []
    for batch_index, batch in enumerate(batches, 1):
        path = output_directory / f"tmbed_batch_{batch_index:02d}.fasta"
        with path.open("w", encoding="utf-8") as handle:
            for record in sorted(batch, key=lambda item: item["gene_id"]):
                handle.write(f">{record['gene_id']}\n{_wrap_fasta_sequence(record['sequence'])}\n")
        rows.append({
            "batch_id": f"{batch_index:02d}",
            "fasta_path": path.as_posix(),
            "protein_chunk_count": str(len(batch)),
            "amino_acid_count": str(amino_acids[batch_index - 1]),
            "fasta_sha256": sha256_file(path),
        })
    return rows


def merge_tmbed_batch_outputs(
    original_records: list[dict[str, str]],
    batch_paths: list[Path],
    output_path: Path,
) -> None:
    predictions: dict[str, dict[str, str]] = {}
    for path in batch_paths:
        for gene_id, prediction in parse_tmbed(path).items():
            if gene_id in predictions:
                raise ValueError(f"Duplicate TMbed prediction across batches: {gene_id}")
            predictions[gene_id] = prediction
    expected = {record["gene_id"] for record in original_records}
    if set(predictions) != expected:
        missing = sorted(expected - set(predictions))
        extra = sorted(set(predictions) - expected)
        raise ValueError(f"TMbed batch coverage mismatch; missing={missing[:10]}, extra={extra[:10]}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        for record in original_records:
            gene_id = record["gene_id"]
            prediction = predictions[gene_id]
            if prediction["sequence"] != record["sequence"]:
                raise ValueError(f"TMbed output sequence mismatch for {gene_id}")
            handle.write(f">{gene_id}\n{record['sequence']}\n{prediction['labels']}\n")


def merge_tmbed_chunks(
    chunk_rows: list[dict[str, str]],
    chunk_predictions: dict[str, dict[str, str]],
) -> dict[str, dict[str, str]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in chunk_rows:
        grouped[row["gene_id"]].append(row)
    merged: dict[str, dict[str, str]] = {}
    for gene_id, rows in grouped.items():
        length = int(rows[0]["protein_length"])
        labels = ["."] * length
        support = [-1] * length
        is_chunked = len(rows) > 1
        for row in rows:
            chunk_id = row["chunk_id"]
            if chunk_id not in chunk_predictions:
                raise ValueError(f"Missing TMbed chunk prediction: {chunk_id}")
            start = int(row["start_1based"]) - 1
            end = int(row["end_1based"])
            prediction = chunk_predictions[chunk_id]
            chunk_labels = prediction["labels"]
            if len(chunk_labels) != end - start:
                raise ValueError(f"Chunk length mismatch for {chunk_id}")
            for local_index, label in enumerate(chunk_labels):
                global_index = start + local_index
                distance = min(local_index, len(chunk_labels) - local_index - 1)
                if label == "S" and start > 0:
                    label = "."  # An internal chunk boundary is not a biological N terminus.
                if distance > support[global_index]:
                    labels[global_index] = label
                    support[global_index] = distance
        merged_labels = "".join(labels)
        summary = summarize_tmbed_labels(merged_labels)
        summary.update({
            "tmbed_labels": merged_labels,
            "tmbed_chunked": str(is_chunked).lower(),
            "tmbed_orientation_reliable": str(not is_chunked).lower(),
        })
        merged[gene_id] = summary
    return merged


def summarize_tmbed_labels(labels: str) -> dict[str, str]:
    segments: list[tuple[str, int, int, str]] = []
    index = 0
    while index < len(labels):
        char = labels[index]
        category = "alpha" if char in "Hh" else "beta" if char in "Bb" else "signal" if char == "S" else ""
        if not category:
            index += 1
            continue
        end = index + 1
        while end < len(labels) and (
            (category == "alpha" and labels[end] in "Hh")
            or (category == "beta" and labels[end] in "Bb")
            or (category == "signal" and labels[end] == "S")
        ):
            end += 1
        orientation = {
            "H": "inside_to_outside", "h": "outside_to_inside",
            "B": "inside_to_outside", "b": "outside_to_inside",
            "S": "not_applicable",
        }[char]
        segments.append((category, index + 1, end, orientation))
        index = end
    alpha = [segment for segment in segments if segment[0] == "alpha"]
    beta = [segment for segment in segments if segment[0] == "beta"]
    signal = [segment for segment in segments if segment[0] == "signal"]
    return {
        "tmbed_signal_peptide": str(bool(signal)).lower(),
        "tmbed_signal_segment": _segment_coordinates(signal),
        "tmbed_alpha_tm_count": str(len(alpha)),
        "tmbed_alpha_tm_segments": _segment_coordinates(alpha, include_orientation=True),
        "tmbed_beta_tm_count": str(len(beta)),
        "tmbed_beta_tm_segments": _segment_coordinates(beta, include_orientation=True),
        "tmbed_any_tm": str(bool(alpha or beta)).lower(),
        "tmbed_multipass": str(len(alpha) + len(beta) >= 2).lower(),
    }


def _segment_coordinates(
    segments: list[tuple[str, int, int, str]], *, include_orientation: bool = False
) -> str:
    if include_orientation:
        return ";".join(f"{start}-{end}:{orientation}" for _, start, end, orientation in segments)
    return ";".join(f"{start}-{end}" for _, start, end, _ in segments)


def integrate_predictions(
    fasta_records: list[dict[str, str]],
    wolf: dict[str, dict[str, str]],
    tmbed: dict[str, dict[str, str]],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for record in fasta_records:
        gene_id = record["gene_id"]
        sequence = record["sequence"]
        if gene_id not in wolf or gene_id not in tmbed:
            raise ValueError(f"Incomplete prediction coverage for {gene_id}")
        row = {
            "gene_id": gene_id,
            "protein_length": str(len(sequence)),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "contains_unknown_residue": str("X" in sequence).lower(),
            **wolf[gene_id],
            **{key: value for key, value in tmbed[gene_id].items() if key != "tmbed_labels"},
        }
        rows.append(row)
    return rows


def read_enhanced_annotation(path: Path) -> dict[str, dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {row["GeneID"]: row for row in rows}


def lipid_candidate_rows(
    integrated_rows: list[dict[str, str]],
    annotations: dict[str, dict[str, str]],
    *,
    forced_roles: dict[str, str] | None = None,
) -> list[dict[str, str]]:
    forced_roles = forced_roles or {}
    integrated = {row["gene_id"]: row for row in integrated_rows}
    selected: list[dict[str, str]] = []
    for gene_id, annotation in annotations.items():
        evidence = " | ".join(annotation.get(column, "") for column in LIPID_ANNOTATION_COLUMNS)
        categories = [name for name, pattern in LIPID_CATEGORY_PATTERNS.items() if pattern.search(evidence)]
        if gene_id in forced_roles and "pufa_synthase" not in categories:
            categories.insert(0, "pufa_synthase")
        if not categories:
            continue
        prediction = integrated.get(gene_id)
        if prediction is None:
            raise ValueError(f"Lipid candidate absent from integrated predictions: {gene_id}")
        annotation_mentions_partial = bool(re.search(r"\b(?:partial|fragment(?:ed)?)\b", evidence, re.I))
        integrity_flags = []
        if prediction["contains_unknown_residue"] == "true":
            integrity_flags.append("input_contains_X")
        if annotation_mentions_partial:
            integrity_flags.append("reference_annotation_mentions_partial")
        selected.append({
            "gene_id": gene_id,
            "priority_role": forced_roles.get(gene_id, ""),
            "lipid_categories": ";".join(categories),
            "gene_locus": f"{annotation.get('chromosome', '')}:{annotation.get('start', '')}-{annotation.get('end', '')}:{annotation.get('strand', '')}",
            "protein_length": prediction["protein_length"],
            "integrity_flags": ";".join(integrity_flags),
            "wolf_primary_raw": prediction["wolf_primary_raw"],
            "wolf_primary_compartment": prediction["wolf_primary_compartment"],
            "wolf_primary_score": prediction["wolf_primary_score"],
            "tmbed_signal_peptide": prediction["tmbed_signal_peptide"],
            "tmbed_alpha_tm_count": prediction["tmbed_alpha_tm_count"],
            "tmbed_alpha_tm_segments": prediction["tmbed_alpha_tm_segments"],
            "tmbed_beta_tm_count": prediction["tmbed_beta_tm_count"],
            "tmbed_multipass": prediction["tmbed_multipass"],
            "tmbed_chunked": prediction["tmbed_chunked"],
            "annotation_evidence": evidence,
        })
    return sorted(
        selected,
        key=lambda row: (not bool(row["priority_role"]), row["lipid_categories"], row["gene_id"]),
    )


def summarize_predictions(rows: Iterable[dict[str, str]]) -> dict[str, object]:
    rows = list(rows)
    return {
        "protein_count": len(rows),
        "wolf_primary_compartments": dict(sorted(Counter(row["wolf_primary_compartment"] for row in rows).items())),
        "tmbed_signal_peptides": sum(row["tmbed_signal_peptide"] == "true" for row in rows),
        "tmbed_any_tm": sum(row["tmbed_any_tm"] == "true" for row in rows),
        "tmbed_multipass": sum(row["tmbed_multipass"] == "true" for row in rows),
        "tmbed_alpha_tm_segments": sum(int(row["tmbed_alpha_tm_count"]) for row in rows),
        "tmbed_beta_tm_segments": sum(int(row["tmbed_beta_tm_count"]) for row in rows),
        "tmbed_chunked_proteins": sum(row["tmbed_chunked"] == "true" for row in rows),
        "tmbed_orientation_unreliable_proteins": sum(
            row["tmbed_orientation_reliable"] == "false" for row in rows
        ),
        "wolf_fallback_chunked_proteins": sum(
            row["wolf_fallback_chunked"] == "true" for row in rows
        ),
        "proteins_with_unknown_residue": sum(row["contains_unknown_residue"] == "true" for row in rows),
    }


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    if not rows:
        raise ValueError(f"Cannot write empty TSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(payload: dict[str, object], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _format_number(value: float) -> str:
    return f"{value:g}"


def _wrap_fasta_sequence(sequence: str, width: int = 60) -> str:
    return "\n".join(sequence[index:index + width] for index in range(0, len(sequence), width))
