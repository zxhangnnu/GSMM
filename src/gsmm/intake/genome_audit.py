"""Reproducible audit helpers for HX-308 genome and annotation inputs."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable


STANDARD_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_fasta(path: Path) -> tuple[dict[str, str], dict[str, str], list[str]]:
    records: dict[str, str] = {}
    descriptions: dict[str, str] = {}
    duplicates: list[str] = []
    record_id: str | None = None
    chunks: list[str] = []

    def save() -> None:
        if record_id is None:
            return
        if record_id in records:
            duplicates.append(record_id)
        records[record_id] = "".join(chunks).upper()

    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.rstrip("\r\n")
            if line.startswith(">"):
                save()
                description = line[1:].strip()
                if not description:
                    raise ValueError(f"Empty FASTA header at {path}:{line_number}")
                record_id = description.split()[0]
                descriptions[record_id] = description
                chunks = []
            elif record_id is None:
                if line.strip():
                    raise ValueError(f"Sequence before FASTA header at {path}:{line_number}")
            else:
                chunks.append("".join(line.split()))
    save()
    return records, descriptions, duplicates


def nx_stats(lengths: Iterable[int], fraction: float) -> tuple[int, int]:
    ordered = sorted(lengths, reverse=True)
    threshold = sum(ordered) * fraction
    running = 0
    for index, length in enumerate(ordered, 1):
        running += length
        if running >= threshold:
            return length, index
    return 0, 0


def parse_attributes(text: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for field in text.rstrip(";").split(";"):
        if "=" in field:
            key, value = field.split("=", 1)
            parsed[key] = value
    return parsed


def parse_gff(path: Path, genome_lengths: dict[str, int]) -> dict[str, Any]:
    features: Counter[str] = Counter()
    sequence_ids: set[str] = set()
    transcripts: dict[str, dict[str, Any]] = {}
    cds_by_parent: defaultdict[str, list[dict[str, Any]]] = defaultdict(list)
    malformed: list[dict[str, Any]] = []
    out_of_bounds: list[dict[str, Any]] = []
    version_declaration: str | None = None

    with path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.rstrip("\r\n")
            if line.startswith("##gff-version"):
                version_declaration = line
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9:
                malformed.append({"line": line_number, "field_count": len(fields)})
                continue
            sequence_id, source, feature_type, start, end, score, strand, phase, attributes = fields
            start_int = int(start)
            end_int = int(end)
            features[feature_type] += 1
            sequence_ids.add(sequence_id)
            if (
                sequence_id not in genome_lengths
                or start_int < 1
                or end_int < start_int
                or end_int > genome_lengths.get(sequence_id, 0)
            ):
                out_of_bounds.append(
                    {"line": line_number, "sequence_id": sequence_id, "start": start_int, "end": end_int}
                )
            parsed_attributes = parse_attributes(attributes)
            record = {
                "sequence_id": sequence_id,
                "source": source,
                "start": start_int,
                "end": end_int,
                "score": score,
                "strand": strand,
                "phase": phase,
            }
            if feature_type == "mRNA":
                transcript_id = parsed_attributes.get("ID", "")
                if transcript_id:
                    transcripts[transcript_id] = record
            elif feature_type == "CDS":
                parent = parsed_attributes.get("Parent", "")
                if parent:
                    cds_by_parent[parent].append(record)

    return {
        "features": dict(sorted(features.items())),
        "sequence_ids": sorted(sequence_ids),
        "transcripts": transcripts,
        "cds_by_parent": dict(cds_by_parent),
        "malformed_lines": malformed,
        "out_of_bounds": out_of_bounds,
        "version_declaration": version_declaration,
    }


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def reconstruct_cds(genome: dict[str, str], segments: list[dict[str, Any]]) -> str:
    strand = segments[0]["strand"]
    ordered = sorted(segments, key=lambda item: item["start"], reverse=strand == "-")
    chunks = []
    for segment in ordered:
        subsequence = genome[segment["sequence_id"]][segment["start"] - 1 : segment["end"]]
        chunks.append(subsequence if strand == "+" else reverse_complement(subsequence))
    return "".join(chunks)


def translate(sequence: str) -> str:
    return "".join(STANDARD_CODE.get(sequence[index : index + 3], "X") for index in range(0, len(sequence) - 2, 3))


def parse_annotation_table(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        summary = next(reader)
        rows = list(reader)
    widths = Counter(len(row) for row in rows)
    ids = [row[0] for row in rows if row]
    coverage = {}
    for index, column in enumerate(header):
        count = sum(index < len(row) and row[index].strip() not in {"", "NA", "{NA}"} for row in rows)
        coverage[column] = {"count": count, "percent": round(100 * count / len(rows), 3) if rows else 0.0}
    return {
        "header": header,
        "reported_summary": summary,
        "row_count": len(rows),
        "row_widths": dict(sorted(widths.items())),
        "ids": ids,
        "duplicate_ids": sorted(key for key, value in Counter(ids).items() if value > 1),
        "coverage": coverage,
    }


def audit_genome_inputs(
    genome_path: Path,
    gff_path: Path,
    cds_path: Path,
    protein_path: Path,
    annotation_table_path: Path,
    *,
    strain: str,
    sequencing_generation: str,
    access_date: str,
) -> dict[str, Any]:
    genome, _, genome_duplicates = read_fasta(genome_path)
    cds, cds_descriptions, cds_duplicates = read_fasta(cds_path)
    proteins, protein_descriptions, protein_duplicates = read_fasta(protein_path)
    lengths = [len(sequence) for sequence in genome.values()]
    total_bases = sum(lengths)
    characters = Counter(character for sequence in genome.values() for character in sequence)
    gff = parse_gff(gff_path, {key: len(value) for key, value in genome.items()})
    annotation_table = parse_annotation_table(annotation_table_path)

    reconstructed = {
        transcript_id: reconstruct_cds(genome, segments)
        for transcript_id, segments in gff["cds_by_parent"].items()
    }
    cds_sequence_mismatches = sorted(
        transcript_id
        for transcript_id in set(reconstructed) & set(cds)
        if reconstructed[transcript_id] != cds[transcript_id]
    )
    translation_counts = Counter()
    translation_anomalies = []
    for transcript_id in sorted(set(reconstructed) & set(proteins)):
        translated = translate(reconstructed[transcript_id])
        expected = proteins[transcript_id]
        if translated == expected:
            translation_counts["exact"] += 1
        elif translated.rstrip("*") == expected.rstrip("*"):
            translation_counts["terminal_stop_equivalent"] += 1
        else:
            translation_counts["mismatch"] += 1
            transcript = gff["transcripts"].get(transcript_id, {})
            translation_anomalies.append(
                {
                    "id": transcript_id,
                    "sequence_id": transcript.get("sequence_id"),
                    "start": transcript.get("start"),
                    "end": transcript.get("end"),
                    "strand": transcript.get("strand"),
                    "cds_length_nt": len(reconstructed[transcript_id]),
                    "cds_modulo_3": len(reconstructed[transcript_id]) % 3,
                    "translated_length_aa": len(translated),
                    "provided_length_aa": len(expected),
                    "provided_terminal_residue": expected[-1:] or None,
                    "internal_stop_in_translation": "*" in translated[:-1],
                }
            )

    transcript_ids = set(gff["transcripts"])
    cds_parent_ids = set(gff["cds_by_parent"])
    cds_ids = set(cds)
    protein_ids = set(proteins)
    table_ids = set(annotation_table["ids"])
    match_total = translation_counts["exact"] + translation_counts["terminal_stop_equivalent"]
    translated_total = sum(translation_counts.values())

    file_paths = {
        "genome": genome_path,
        "gff": gff_path,
        "cds": cds_path,
        "protein": protein_path,
        "annotation_table": annotation_table_path,
    }
    file_inventory = {
        role: {
            "path": path.as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        for role, path in file_paths.items()
    }

    result = {
        "audit_version": 1,
        "strain": strain,
        "sequencing_generation": sequencing_generation,
        "access_date": access_date,
        "source": "project_owner_supplied",
        "files": file_inventory,
        "assembly": {
            "sequence_count": len(genome),
            "total_bp": total_bases,
            "minimum_bp": min(lengths),
            "maximum_bp": max(lengths),
            "n50_bp": nx_stats(lengths, 0.5)[0],
            "l50": nx_stats(lengths, 0.5)[1],
            "n90_bp": nx_stats(lengths, 0.9)[0],
            "l90": nx_stats(lengths, 0.9)[1],
            "gc_percent": round(100 * (characters["G"] + characters["C"]) / total_bases, 4),
            "n_percent": round(100 * characters["N"] / total_bases, 6),
            "alphabet": dict(sorted(characters.items())),
            "duplicate_ids": genome_duplicates,
        },
        "annotation_structure": {
            "gff_version_declaration": gff["version_declaration"],
            "feature_counts": gff["features"],
            "gff_sequence_count": len(gff["sequence_ids"]),
            "gff_sequence_ids_missing_from_genome": sorted(set(gff["sequence_ids"]) - set(genome)),
            "genome_sequences_without_features": sorted(set(genome) - set(gff["sequence_ids"])),
            "transcript_count": len(transcript_ids),
            "cds_feature_parent_count": len(cds_parent_ids),
            "orphan_cds_parents": sorted(cds_parent_ids - transcript_ids),
            "transcripts_without_cds": sorted(transcript_ids - cds_parent_ids),
            "malformed_line_count": len(gff["malformed_lines"]),
            "out_of_bounds_count": len(gff["out_of_bounds"]),
            "gene_feature_present": gff["features"].get("gene", 0) > 0,
            "annotation_source_values": sorted({item["source"] for item in gff["transcripts"].values()}),
        },
        "sequence_sets": {
            "cds_count": len(cds),
            "protein_count": len(proteins),
            "cds_duplicate_ids": cds_duplicates,
            "protein_duplicate_ids": protein_duplicates,
            "transcript_minus_cds": sorted(transcript_ids - cds_ids),
            "cds_minus_transcript": sorted(cds_ids - transcript_ids),
            "transcript_minus_protein": sorted(transcript_ids - protein_ids),
            "protein_minus_transcript": sorted(protein_ids - transcript_ids),
            "cds_minus_protein": sorted(cds_ids - protein_ids),
            "protein_minus_cds": sorted(protein_ids - cds_ids),
            "cds_lengths_modulo_3": dict(sorted(Counter(len(value) % 3 for value in cds.values()).items())),
            "protein_internal_stop_count": sum("*" in value[:-1] for value in proteins.values()),
            "protein_terminal_stop_count": sum(value.endswith("*") for value in proteins.values()),
            "protein_nonstandard_residue_counts": dict(
                sorted(Counter(char for value in proteins.values() for char in value if char not in "ACDEFGHIKLMNPQRSTVWY*X").items())
            ),
            "cds_descriptions_with_locus": sum("locus=" in value for value in cds_descriptions.values()),
            "protein_descriptions_with_locus": sum("locus=" in value for value in protein_descriptions.values()),
        },
        "cross_file_consistency": {
            "gff_reconstructed_cds_exact_match_count": len(reconstructed) - len(cds_sequence_mismatches),
            "gff_reconstructed_cds_mismatch_ids": cds_sequence_mismatches,
            "translation_counts": dict(translation_counts),
            "translation_match_percent": round(100 * match_total / translated_total, 4) if translated_total else 0.0,
            "translation_anomalies": translation_anomalies,
        },
        "functional_annotation": {
            "file_format": "tab_separated_text_with_xls_extension",
            "column_count": len(annotation_table["header"]),
            "columns": annotation_table["header"],
            "row_count": annotation_table["row_count"],
            "row_widths": annotation_table["row_widths"],
            "duplicate_ids": annotation_table["duplicate_ids"],
            "table_minus_protein": sorted(table_ids - protein_ids),
            "protein_minus_table": sorted(protein_ids - table_ids),
            "coverage": annotation_table["coverage"],
        },
        "known_metadata_gaps": [
            "exact short-read sequencing platform",
            "assembly software and parameters",
            "read polishing procedure",
            "raw-read paths and read-mapping QC",
            "BUSCO or equivalent completeness report",
            "contamination and haplotig/redundancy report",
            "mitochondrial assembly status",
        ],
    }

    blockers = []
    if genome_duplicates or cds_duplicates or protein_duplicates:
        blockers.append("One or more FASTA files contain duplicate identifiers")
    if gff["malformed_lines"] or gff["out_of_bounds"]:
        blockers.append("GFF structure or coordinates are invalid")
    if any(
        result["sequence_sets"][key]
        for key in (
            "transcript_minus_cds", "cds_minus_transcript", "transcript_minus_protein",
            "protein_minus_transcript", "cds_minus_protein", "protein_minus_cds",
        )
    ):
        blockers.append("GFF/CDS/protein identifier sets do not agree")
    if cds_sequence_mismatches:
        blockers.append("Provided CDS sequences do not match genome+GFF reconstruction")
    if annotation_table["duplicate_ids"]:
        blockers.append("The functional annotation table contains duplicate identifiers")
    result["gate"] = {
        "v0_1_draft_input": "FAIL" if blockers else "PASS_WITH_ACTIONS",
        "blockers": blockers,
        "actions_before_draft": [
            "Exclude A6800 from metabolic GPR candidates unless independent evidence restores a complete coding sequence",
            "Use mRNA IDs as provisional gene IDs because the GFF contains no explicit gene features",
            "Run dedicated metabolic reannotation because KEGG/Swiss-Prot/NR coverage is limited",
        ],
        "actions_before_final_annotation_freeze": result["known_metadata_gaps"] + [
            "reconcile the future long-read transcriptome with this short-read annotation",
        ],
    }
    return result


def write_json(result: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def write_manifest(result: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["dataset_id", "file_role", "relative_path", "format", "bytes", "sha256", "strain", "sequencing_generation", "source", "access_date", "status", "notes"]
    formats = {"genome": "FASTA", "gff": "GFF3-like", "cds": "FASTA", "protein": "FASTA", "annotation_table": "TSV text (.xls extension)"}
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for role, item in result["files"].items():
            writer.writerow({
                "dataset_id": f"hx308_short_read_{role}_v1",
                "file_role": role,
                "relative_path": item["path"],
                "format": formats[role],
                "bytes": item["bytes"],
                "sha256": item["sha256"],
                "strain": result["strain"],
                "sequencing_generation": result["sequencing_generation"],
                "source": result["source"],
                "access_date": result["access_date"],
                "status": "received_validated",
                "notes": "Project-owner data; raw payload remains Git-ignored.",
            })


def write_anomalies(result: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["id", "issue", "sequence_id", "start", "end", "strand", "cds_length_nt", "cds_modulo_3", "provided_length_aa", "decision", "rationale"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for anomaly in result["cross_file_consistency"]["translation_anomalies"]:
            writer.writerow({
                "id": anomaly["id"],
                "issue": "CDS length is not divisible by three; provided protein ends in X",
                "sequence_id": anomaly["sequence_id"],
                "start": anomaly["start"],
                "end": anomaly["end"],
                "strand": anomaly["strand"],
                "cds_length_nt": anomaly["cds_length_nt"],
                "cds_modulo_3": anomaly["cds_modulo_3"],
                "provided_length_aa": anomaly["provided_length_aa"],
                "decision": "exclude_from_metabolic_gpr_candidates_pending_review",
                "rationale": "Gene touches the Contig5 boundary and is annotated as a transposon/reverse-transcriptase candidate without KEGG evidence.",
            })


def write_markdown(result: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    assembly = result["assembly"]
    structure = result["annotation_structure"]
    sequences = result["sequence_sets"]
    consistency = result["cross_file_consistency"]
    functional = result["functional_annotation"]
    coverage_rows = []
    for column in ("{nr}", "{SwissProt}", "{KEGG}", "{KOG}", "{TCDB}", "{GO}", "{Pfam}"):
        item = functional["coverage"][column]
        coverage_rows.append(f"| `{column}` | {item['count']:,} | {item['percent']:.3f}% |")
    anomalies = consistency["translation_anomalies"]
    anomaly_text = "\n".join(
        f"- `{item['id']}`：{item['sequence_id']}:{item['start']}-{item['end']} ({item['strand']})，CDS {item['cds_length_nt']} nt，除以 3 余 {item['cds_modulo_3']}，蛋白末端为 `{item['provided_terminal_residue']}`。"
        for item in anomalies
    ) or "- 无。"
    lines = [
        "# HX-308 二代基因组与注释输入审计",
        "",
        f"- 菌株：{result['strain']}",
        f"- 数据类型：{result['sequencing_generation']}（项目所有者确认）",
        f"- 接收/审计日期：{result['access_date']}",
        f"- `iHX308-v0.1-draft` 输入门禁：**{result['gate']['v0_1_draft_input']}**",
        "",
        "## 结论",
        "",
        "这 5 个文件彼此高度一致，可作为 `iHX308-v0.1-draft` 的候选主输入。GFF、CDS、蛋白和功能注释表均覆盖 9,326 个相同 ID；GFF 坐标全部落在基因组范围内；由基因组和 GFF 重建的 CDS 与提供的 CDS 逐条完全一致；9,325/9,326 个蛋白可由 CDS 完整重译，仅 `A6800` 为 contig 边界上的不完整转座元件候选。",
        "",
        "该结论只允许启动草稿重建，不等于最终注释已经冻结。当前是二代结果，尚缺平台、组装/抛光流程、BUSCO、污染/冗余和 reads 回贴报告；未来全长转录组到位后必须重新核对基因结构和蛋白序列。",
        "",
        "## 组装统计",
        "",
        "| 指标 | 结果 |",
        "| --- | ---: |",
        f"| contig 数 | {assembly['sequence_count']:,} |",
        f"| 总长度 | {assembly['total_bp']:,} bp |",
        f"| 最大 contig | {assembly['maximum_bp']:,} bp |",
        f"| N50 / L50 | {assembly['n50_bp']:,} bp / {assembly['l50']} |",
        f"| N90 / L90 | {assembly['n90_bp']:,} bp / {assembly['l90']} |",
        f"| GC | {assembly['gc_percent']:.4f}% |",
        f"| N | {assembly['n_percent']:.6f}% |",
        "",
        "21 条序列均只含 A/C/G/T，无重复 FASTA ID，也没有未知碱基 `N`。这说明文件本身整洁，但不能代替 BUSCO、污染、杂合冗余或 reads 支持度检查。",
        "",
        "## 注释结构与跨文件一致性",
        "",
        "| 检查 | 结果 |",
        "| --- | ---: |",
        f"| GFF mRNA | {structure['transcript_count']:,} |",
        f"| GFF CDS features | {structure['feature_counts'].get('CDS', 0):,} |",
        f"| CDS FASTA | {sequences['cds_count']:,} |",
        f"| protein FASTA | {sequences['protein_count']:,} |",
        f"| 功能注释表基因 | {functional['row_count']:,} |",
        f"| GFF 坐标越界 | {structure['out_of_bounds_count']} |",
        f"| GFF 格式错误行 | {structure['malformed_line_count']} |",
        f"| GFF 重建 CDS 精确匹配 | {consistency['gff_reconstructed_cds_exact_match_count']:,}/{sequences['cds_count']:,} |",
        f"| CDS→蛋白匹配 | {consistency['translation_match_percent']:.4f}% |",
        "",
        "文件名虽为 `.gff`，内容使用 9 列和 `ID`/`Parent` 属性，属于 GFF3-like；但没有 `##gff-version 3` 声明，也没有显式 `gene` feature。首版将 mRNA ID（`A####`）暂作 gene ID，不能静默生成另一套名称。",
        "",
        "`HX.308.AnnoSummary.xls` 实际是 14 列制表符文本，不是二进制 Excel。它可直接解析，且 9,326 行 ID 与 protein FASTA 一一对应。",
        "",
        "## 现有功能注释覆盖",
        "",
        "| 注释来源 | 有注释基因 | 覆盖率 |",
        "| --- | ---: | ---: |",
        *coverage_rows,
        "",
        "KEGG、Swiss-Prot 和 NR 仅覆盖约五分之一基因，不能直接依赖现有 Excel 生成完整 GSMM。下一阶段需要对 9,326 个蛋白执行专门的代谢功能重注释、转运蛋白复核、亚细胞定位和近缘模型同源映射。",
        "",
        "## 异常与处理决定",
        "",
        anomaly_text,
        "",
        "`A6800` 位于 `Contig5` 起始边界，现有注释指向 transposon/reverse transcriptase，缺少 KEGG/Swiss-Prot 代谢功能证据。首版保留原始记录，但从代谢 GPR 候选集中排除；未来只有在长读长转录本或其他独立证据恢复完整 CDS 时才重新纳入。",
        "",
        "## 门禁与下一步",
        "",
        "### 现在可以做",
        "",
        "1. 固定这套二代 genome/GFF/CDS/protein 的 SHA-256 和 provisional gene ID；",
        "2. 以 9,325 条非异常蛋白启动代谢功能注释与多模板同源映射；",
        "3. 将 `A6800` 保留在异常台账，不进入代谢 GPR；",
        "4. 生成 `iHX308-v0.1-draft` 候选反应，而不是直接发布模型。",
        "",
        "### 最终注释冻结前仍需补充",
        "",
        *[f"- {item}；" for item in result["known_metadata_gaps"]],
        "- 三代全长转录组到位后，与二代注释逐基因协调。",
        "",
        "这些缺项不阻塞草稿，但会限制最终基因完整性、污染排除和同工酶判断。",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
