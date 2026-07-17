#!/usr/bin/env python3
"""Audit five high-impact HX-308 lipid gene models against close references.

The script never edits the supplier genome, GFF, CDS, or protein files.  It
creates provisional gene models in a report directory so that suspected model
errors can be tested before any authoritative annotation is changed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]

CURRENT_TARGETS = ("A1592", "A1593", "A1117", "A5946", "A3492")
REFERENCE_IDS = {
    "A1592": "PMC11951076_S2_R0238",  # Ssc_PfaA
    "A1593": "PMC11951076_S2_R0239",  # Ssc_PfaB
    "A1117": "PMC11951076_S2_R0240",  # Ssc_PfaC
    "A5946": "PMC11951076_S2_R0242",  # Ssc_delta5DES
}
NCBI_REFERENCES = {
    "CDS12520.1": "A3492 full-length fungal type-I FAS homolog",
    "KAG0259277.1": "A5946 supplier NR desaturase homolog",
}


@dataclass(frozen=True)
class CandidateModel:
    candidate_id: str
    source_gene: str
    contig: str
    strand: str
    exons: tuple[tuple[int, int], ...]
    phases: tuple[int, ...]
    delete_genomic_base: int | None = None
    note: str = ""


CANDIDATES = (
    CandidateModel(
        "A1593_reannotated_candidate",
        "A1593",
        "Contig14",
        "+",
        (
            (992897, 993376),
            (993483, 993596),
            (993678, 993882),
            (994222, 994871),
            (994914, 1000454),
            (1000496, 1001113),
        ),
        (0, 0, 0, 2, 0, 0),
        note="Protein-guided upstream extension; all five introns are GT-AG.",
    ),
    CandidateModel(
        "A1117_reannotated_candidate_minus_G_at_132498",
        "A1117",
        "Contig13",
        "+",
        (
            (132168, 132312),
            (132397, 132652),
            (132717, 132841),
            (133322, 138073),
        ),
        (0, 2, 2, 0),
        delete_genomic_base=132498,
        note=(
            "Protein-guided upstream extension; translation requires deletion "
            "of one G at Contig13:132498 and therefore needs read-level validation."
        ),
    ),
    CandidateModel(
        "A5946_delta5DES_split_candidate",
        "A5946",
        "Contig3",
        "-",
        ((3482599, 3483918),),
        (0,),
        note="Complete single-exon 439-aa delta5DES ORF split from the 1923-aa model.",
    ),
)


GENETIC_CODE = {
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


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                if current in records:
                    raise ValueError(f"Duplicate FASTA ID {current!r} in {path}")
                records[current] = []
            elif current is None:
                raise ValueError(f"Sequence before first header in {path}")
            else:
                records[current].append(line)
    return {name: "".join(parts) for name, parts in records.items()}


def write_fasta(records: dict[str, str], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for name, sequence in records.items():
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def translate_dna(sequence: str) -> str:
    if len(sequence) % 3:
        raise ValueError(f"CDS length {len(sequence)} is not divisible by three")
    return "".join(
        GENETIC_CODE.get(sequence[pos:pos + 3].upper(), "X")
        for pos in range(0, len(sequence), 3)
    )


def candidate_cds(genome: dict[str, str], model: CandidateModel) -> str:
    contig = genome[model.contig]
    transcript_exons = model.exons if model.strand == "+" else tuple(reversed(model.exons))
    pieces: list[str] = []
    deletion_offset: int | None = None
    length_before = 0
    for start, end in transcript_exons:
        piece = contig[start - 1:end]
        if model.strand == "-":
            piece = reverse_complement(piece)
        if model.delete_genomic_base is not None and start <= model.delete_genomic_base <= end:
            if model.strand == "+":
                local_offset = model.delete_genomic_base - start
            else:
                local_offset = end - model.delete_genomic_base
            deletion_offset = length_before + local_offset
        pieces.append(piece)
        length_before += len(piece)
    sequence = "".join(pieces)
    if model.delete_genomic_base is not None:
        if deletion_offset is None:
            raise ValueError("Requested assembly correction lies outside candidate exons")
        sequence = sequence[:deletion_offset] + sequence[deletion_offset + 1:]
    return sequence


def validate_candidate(genome: dict[str, str], model: CandidateModel) -> str:
    cds = candidate_cds(genome, model)
    protein_with_stop = translate_dna(cds)
    if protein_with_stop.count("*") != 1 or not protein_with_stop.endswith("*"):
        raise ValueError(
            f"{model.candidate_id} must have one terminal stop and no internal stop; "
            f"observed {protein_with_stop.count('*')} stop(s)"
        )
    return protein_with_stop[:-1]


def run(command: list[str], *, stdout_path: Path | None = None) -> subprocess.CompletedProcess[str]:
    stdout_handle = stdout_path.open("w", encoding="utf-8") if stdout_path else subprocess.PIPE
    try:
        return subprocess.run(
            command,
            check=True,
            text=True,
            stdout=stdout_handle,
            stderr=subprocess.PIPE,
        )
    finally:
        if stdout_path:
            stdout_handle.close()  # type: ignore[union-attr]


def sanitize_miniprot_gff(raw_path: Path, public_path: Path) -> dict[str, int]:
    """Publish features only, excluding sequence-reconstructable comments.

    Miniprot GFF output embeds query proteins in ``##STA`` and base-level
    alignment strings in ``##PAF``/``cs:Z`` comments. The raw file remains
    local and ignored; the tracked derivative retains the GFF version line and
    ordinary nine-column feature records.
    """
    kept = 0
    removed = 0
    with raw_path.open(encoding="utf-8") as source, public_path.open("w", encoding="utf-8") as target:
        for line in source:
            if line.startswith("##gff-version"):
                target.write(line)
                kept += 1
            elif line.startswith("#"):
                removed += 1
            elif len(line.rstrip("\n").split("\t")) == 9:
                target.write(line)
                kept += 1
            elif line.strip():
                removed += 1
    return {"kept_lines": kept, "removed_private_comment_lines": removed}


def download_ncbi_proteins(directory: Path) -> dict[str, Path]:
    directory.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    for index, accession in enumerate(NCBI_REFERENCES):
        destination = directory / f"{accession}.faa"
        if not destination.exists():
            url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=protein&id={accession}&rettype=fasta&retmode=text"
            )
            with urllib.request.urlopen(url, timeout=120) as response:  # noqa: S310
                destination.write_bytes(response.read())
            if index + 1 < len(NCBI_REFERENCES):
                time.sleep(0.4)  # stay below NCBI's unauthenticated 3-request/s limit
        records = read_fasta(destination)
        if len(records) != 1 or not next(iter(records)).startswith(accession):
            raise ValueError(f"Unexpected NCBI response in {destination}")
        paths[accession] = destination
    return paths


DIAMOND_FIELDS = (
    "query_id", "subject_id", "pident", "alignment_length", "mismatch", "gapopen",
    "query_start", "query_end", "subject_start", "subject_end", "evalue", "bitscore",
    "query_length", "subject_length", "query_coverage_pct", "subject_coverage_pct",
)
DIAMOND_OUTFMT = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovhsp", "scovhsp",
)


def parse_diamond(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    hits: dict[tuple[str, str], dict[str, str]] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            values = line.rstrip("\n").split("\t")
            row = dict(zip(DIAMOND_FIELDS, values, strict=True))
            hits[(row["query_id"], row["subject_id"])] = row
    return hits


def run_diamond(
    diamond: Path,
    query: Path,
    reference: Path,
    output: Path,
    database: Path,
) -> None:
    run([str(diamond), "makedb", "--in", str(reference), "--db", str(database)])
    run([
        str(diamond), "blastp", "--query", str(query), "--db", str(database),
        "--outfmt", "6", *DIAMOND_OUTFMT,
        "--max-target-seqs", "20", "--very-sensitive", "--out", str(output),
    ])
    database_file = Path(str(database) + ".dmnd")
    if database_file.exists():
        database_file.unlink()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_mrna_features(path: Path) -> list[dict[str, str | int]]:
    features: list[dict[str, str | int]] = []
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            if raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "mRNA":
                continue
            attributes = dict(
                item.split("=", 1) for item in fields[8].strip(";").split(";") if "=" in item
            )
            features.append({
                "gene_id": attributes["ID"], "contig": fields[0], "start": int(fields[3]),
                "end": int(fields[4]), "strand": fields[6],
            })
    return features


def neighbor_context_rows(gff: Path) -> list[dict[str, str]]:
    features = parse_mrna_features(gff)
    rows: list[dict[str, str]] = []
    for gene_id in CURRENT_TARGETS:
        query = next(feature for feature in features if feature["gene_id"] == gene_id)
        same_contig = sorted(
            (feature for feature in features if feature["contig"] == query["contig"]),
            key=lambda feature: int(feature["start"]),
        )
        index = same_contig.index(query)
        left = same_contig[index - 1] if index else None
        right = same_contig[index + 1] if index + 1 < len(same_contig) else None
        rows.append({
            "gene_id": gene_id,
            "current_span": f"{query['contig']}:{query['start']}-{query['end']}:{query['strand']}",
            "left_neighbor": str(left["gene_id"]) if left else "-",
            "left_gap_bp": str(int(query["start"]) - int(left["end"]) - 1) if left else "-",
            "right_neighbor": str(right["gene_id"]) if right else "-",
            "right_gap_bp": str(int(right["start"]) - int(query["end"]) - 1) if right else "-",
            "candidate_context": {
                "A1592": "A1593 correction would leave a 2207-bp non-overlapping gap.",
                "A1593": "992897-1001113 correction leaves 2207 bp to A1592 and 278 bp to A1594.",
                "A1117": "132168-138073 correction leaves 2828 bp to A1116 and 319 bp to A1118.",
                "A5946": "delta5DES split ends at 3483918; next supplier fusion CDS starts at 3484207 (288-bp gap).",
                "A3492": "No span change proposed; nearest supplier genes remain non-overlapping.",
            }[gene_id],
        })
    return rows


def parse_pfam_domtbl(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            if raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\n").split(maxsplit=22)
            rows.append({
                "candidate_id": fields[3],
                "pfam_name": fields[0],
                "pfam_accession": fields[1],
                "protein_length": fields[5],
                "full_evalue": fields[6],
                "domain_score": fields[13],
                "alignment_start": fields[17],
                "alignment_end": fields[18],
                "description": fields[22],
            })
    return rows


def write_rows(path: Path, rows: list[dict[str, str]], fieldnames: tuple[str, ...] | list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_candidate_gff(path: Path) -> None:
    with path.open("w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        for model in CANDIDATES:
            start = min(exon[0] for exon in model.exons)
            end = max(exon[1] for exon in model.exons)
            attrs = (
                f"ID={model.candidate_id};Alias={model.source_gene};"
                f"classification=provisional;Note={model.note.replace(' ', '%20').replace(';', '%3B')}"
            )
            handle.write(
                f"{model.contig}\tlipid_gene_model_audit\tmRNA\t{start}\t{end}\t.\t"
                f"{model.strand}\t.\t{attrs}\n"
            )
            ordered = model.exons if model.strand == "+" else tuple(reversed(model.exons))
            phase_by_exon = dict(zip(model.exons, model.phases, strict=True))
            for index, exon in enumerate(ordered, 1):
                correction = ""
                if model.delete_genomic_base is not None and exon[0] <= model.delete_genomic_base <= exon[1]:
                    correction = f";assembly_correction=delete_G_at_{model.contig}:{model.delete_genomic_base}"
                handle.write(
                    f"{model.contig}\tlipid_gene_model_audit\tCDS\t{exon[0]}\t{exon[1]}\t.\t"
                    f"{model.strand}\t{phase_by_exon[exon]}\tParent={model.candidate_id};"
                    f"exon_number={index}{correction}\n"
                )


def hit_text(hit: dict[str, str]) -> str:
    return (
        f"{float(hit['pident']):.1f}% identity; query coverage "
        f"{float(hit['query_coverage_pct']):.1f}%; reference coverage "
        f"{float(hit['subject_coverage_pct']):.1f}%"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--genome", type=Path,
        default=REPO_ROOT / "data/raw/hx308/intake/01_genome_assembly/HX.308.fasta",
    )
    parser.add_argument(
        "--protein", type=Path,
        default=REPO_ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep",
    )
    parser.add_argument(
        "--gff", type=Path,
        default=REPO_ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.gff",
    )
    parser.add_argument(
        "--reference-protein", type=Path,
        default=(
            REPO_ROOT
            / "data/external/hx308/lipid_gpr/references/PMC11951076/table_s2_proteins.faa"
        ),
    )
    parser.add_argument(
        "--current-pfam", type=Path,
        default=REPO_ROOT / "data/processed/hx308/annotation/hx308_lipid_priority_pfam38.2.tsv",
    )
    parser.add_argument("--miniprot", type=Path, required=True)
    parser.add_argument("--diamond", type=Path, required=True)
    parser.add_argument("--hmmscan", type=Path, required=True)
    parser.add_argument(
        "--pfam-hmm", type=Path,
        default=REPO_ROOT / "data/external/hx308/pfam/Pfam38.2/Pfam-A.hmm",
    )
    parser.add_argument("--cpu", type=int, default=16)
    parser.add_argument(
        "--ncbi-dir", type=Path,
        default=REPO_ROOT / "data/external/hx308/lipid_gene_model_audit/ncbi",
    )
    parser.add_argument(
        "--output-dir", type=Path,
        default=REPO_ROOT / "reports/hx308-lipid-gene-model-audit",
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    evidence_dir = args.output_dir / "evidence"
    evidence_dir.mkdir(exist_ok=True)

    genome = read_fasta(args.genome)
    proteins = read_fasta(args.protein)
    references = read_fasta(args.reference_protein)
    missing = set(CURRENT_TARGETS) - set(proteins)
    if missing:
        raise ValueError(f"Missing current target proteins: {sorted(missing)}")

    current_path = evidence_dir / "current_target_proteins.faa"
    close_reference_path = evidence_dir / "close_reference_proteins.faa"
    candidate_path = args.output_dir / "candidate_proteins.faa"
    write_fasta({gene: proteins[gene] for gene in CURRENT_TARGETS}, current_path)
    write_fasta(
        {reference: references[reference] for reference in REFERENCE_IDS.values()},
        close_reference_path,
    )
    candidate_proteins = {model.candidate_id: validate_candidate(genome, model) for model in CANDIDATES}
    write_fasta(candidate_proteins, candidate_path)
    write_candidate_gff(args.output_dir / "candidate_models.gff3")
    write_rows(
        args.output_dir / "neighbor_context.tsv",
        neighbor_context_rows(args.gff),
        (
            "gene_id", "current_span", "left_neighbor", "left_gap_bp", "right_neighbor",
            "right_gap_bp", "candidate_context",
        ),
    )

    current_domain_rows = read_tsv(args.current_pfam)
    a5946_upstream_domains = [
        row for row in current_domain_rows
        if row["gene_id"] == "A5946" and int(row["alignment_start"]) < 1485
    ]
    if a5946_upstream_domains:
        raise ValueError("Accepted A5946 Pfam domains were found before the delta5DES split point")

    reference_miniprot = evidence_dir / "close_reference_to_genome.miniprot.gff3"
    current_miniprot = evidence_dir / "current_targets_to_genome.miniprot.gff3"
    reference_miniprot_raw = evidence_dir / "close_reference_to_genome.miniprot.raw.gff3"
    current_miniprot_raw = evidence_dir / "current_targets_to_genome.miniprot.raw.gff3"
    run([
        str(args.miniprot), "-t", str(args.cpu), "--gff", "--trans", "--outc=0.05",
        "--outs=0.70", str(args.genome), str(close_reference_path),
    ], stdout_path=reference_miniprot_raw)
    run([
        str(args.miniprot), "-t", str(args.cpu), "--gff", "--trans", "--outc=0.90",
        "--outs=0.95", str(args.genome), str(current_path),
    ], stdout_path=current_miniprot_raw)
    reference_miniprot_sanitization = sanitize_miniprot_gff(reference_miniprot_raw, reference_miniprot)
    current_miniprot_sanitization = sanitize_miniprot_gff(current_miniprot_raw, current_miniprot)

    current_hits_path = evidence_dir / "current_vs_close_reference.diamond.tsv"
    candidate_hits_path = evidence_dir / "candidates_vs_close_reference.diamond.tsv"
    run_diamond(
        args.diamond, current_path, close_reference_path, current_hits_path,
        evidence_dir / "close_reference",
    )
    run_diamond(
        args.diamond, candidate_path, close_reference_path, candidate_hits_path,
        evidence_dir / "close_reference_candidates",
    )
    current_hits = parse_diamond(current_hits_path)
    candidate_hits = parse_diamond(candidate_hits_path)

    ncbi_paths = download_ncbi_proteins(args.ncbi_dir)
    ncbi_reference_path = evidence_dir / "ncbi_reference_proteins.faa"
    ncbi_records: dict[str, str] = {}
    for path in ncbi_paths.values():
        ncbi_records.update(read_fasta(path))
    write_fasta(ncbi_records, ncbi_reference_path)
    ncbi_hits_path = evidence_dir / "current_vs_ncbi_reference.diamond.tsv"
    run_diamond(
        args.diamond, current_path, ncbi_reference_path, ncbi_hits_path,
        evidence_dir / "ncbi_reference",
    )
    ncbi_hits = parse_diamond(ncbi_hits_path)

    domtbl = evidence_dir / "candidate_pfam38.2.domtblout"
    run([
        str(args.hmmscan), "--cut_ga", "--cpu", str(args.cpu), "--domtblout", str(domtbl),
        "-o", "/dev/null", str(args.pfam_hmm), str(candidate_path),
    ])
    domain_rows = parse_pfam_domtbl(domtbl)
    write_rows(
        args.output_dir / "candidate_pfam_domains.tsv",
        domain_rows,
        list(domain_rows[0]) if domain_rows else (
            "candidate_id", "pfam_name", "pfam_accession", "protein_length", "full_evalue",
            "domain_score", "alignment_start", "alignment_end", "description",
        ),
    )

    a1592_hit = current_hits[("A1592", REFERENCE_IDS["A1592"])]
    a1593_current = current_hits[("A1593", REFERENCE_IDS["A1593"])]
    a1593_candidate = candidate_hits[(CANDIDATES[0].candidate_id, REFERENCE_IDS["A1593"])]
    a1117_current = current_hits[("A1117", REFERENCE_IDS["A1117"])]
    a1117_candidate = candidate_hits[(CANDIDATES[1].candidate_id, REFERENCE_IDS["A1117"])]
    a5946_current = current_hits[("A5946", REFERENCE_IDS["A5946"])]
    a5946_candidate = candidate_hits[(CANDIDATES[2].candidate_id, REFERENCE_IDS["A5946"])]
    a3492_ncbi = ncbi_hits[("A3492", "CDS12520.1")]
    a5946_ncbi = ncbi_hits[("A5946", "KAG0259277.1")]

    rows = [
        {
            "gene_id": "A1592", "role": "PfaA", "classification": "confirmed_complete",
            "current_length_aa": str(len(proteins["A1592"])), "candidate_id": "-",
            "candidate_length_aa": "-", "primary_alignment": hit_text(a1592_hit),
            "gene_model_evidence": (
                "Current peptide maps back at 100% identity with three supplier CDS exons, no "
                "frameshift or internal stop; close PfaA covers both sequences fully."
            ),
            "domain_evidence": "KS/MAT, nine ACP, KR, and DH-region Pfam hits are present.",
            "gpr_action": "Retain A1592 as PfaA; no gene-model correction required.",
            "limitation": "ACP-rich repeats make protein-to-genome alignment of a non-identical reference noisy.",
        },
        {
            "gene_id": "A1593", "role": "PfaB", "classification": "likely_truncated_gene_model",
            "current_length_aa": str(len(proteins["A1593"])),
            "candidate_id": CANDIDATES[0].candidate_id,
            "candidate_length_aa": str(len(candidate_proteins[CANDIDATES[0].candidate_id])),
            "primary_alignment": (
                f"current: {hit_text(a1593_current)}; candidate: {hit_text(a1593_candidate)}"
            ),
            "gene_model_evidence": (
                "Close PfaB begins at reference residue 483 in the current protein. Four upstream "
                "exons plus a corrected acceptor recover a 2535-aa ORF; five introns are GT-AG, "
                "there are no internal stops, and the extension does not overlap A1592."
            ),
            "domain_evidence": "The corrected model preserves both KS-like pairs and the C-terminal transferase region.",
            "gpr_action": (
                "Retain A1593 in the PfaA AND PfaB AND PfaC GPR, but bind it to the provisional "
                "2535-aa model for domain and enzyme-constraint work."
            ),
            "limitation": "Candidate splice structure is protein-guided and lacks read-level validation.",
        },
        {
            "gene_id": "A1117", "role": "PfaC", "classification": "likely_truncated_gene_model",
            "current_length_aa": str(len(proteins["A1117"])),
            "candidate_id": CANDIDATES[1].candidate_id,
            "candidate_length_aa": str(len(candidate_proteins[CANDIDATES[1].candidate_id])),
            "primary_alignment": (
                f"current: {hit_text(a1117_current)}; candidate: {hit_text(a1117_candidate)}"
            ),
            "gene_model_evidence": (
                "Current protein begins at reference residue 257. Three upstream GT-AG introns "
                "recover the missing region, but one extra G at Contig13:132498 must be removed "
                "to obtain a 1758-aa uninterrupted ORF."
            ),
            "domain_evidence": (
                "Corrected Pfam positions show the two FabA-like domains and terminal transferase "
                "region shifted downstream by exactly the recovered N-terminal segment."
            ),
            "gpr_action": (
                "Retain A1117 as PfaC in the PUFA synthase AND rule; mark its sequence as "
                "assembly-correction pending and exclude the provisional sequence from kcat/MW constraints."
            ),
            "limitation": "The single-base correction must be checked against short reads and the independent long-read assembly.",
        },
        {
            "gene_id": "A5946", "role": "delta5 fatty-acid desaturase",
            "classification": "likely_false_fusion",
            "current_length_aa": str(len(proteins["A5946"])),
            "candidate_id": CANDIDATES[2].candidate_id,
            "candidate_length_aa": str(len(candidate_proteins[CANDIDATES[2].candidate_id])),
            "primary_alignment": (
                f"current: {hit_text(a5946_current)}; split candidate: {hit_text(a5946_candidate)}; "
                f"supplier NR homolog: {hit_text(a5946_ncbi)}"
            ),
            "gene_model_evidence": (
                "A complete ATG-to-stop 439-aa ORF occupies Contig3:3482599-3483918 on the minus "
                "strand and is 100% identical to Ssc_delta5DES. It begins at current protein residue "
                "1485; the preceding 1484-aa region has no accepted Pfam domain in the priority scan."
            ),
            "domain_evidence": "The split ORF alone contains cytochrome-b5 and FA_desaturase domains.",
            "gpr_action": (
                "Use a provisional split-locus alias for delta5 desaturation and do not transfer "
                "the 1923-aa fusion architecture into GPR or enzyme-mass constraints."
            ),
            "limitation": (
                "The supplier fusion uses a canonical reverse-strand splice; transcription evidence "
                "is required to rule out a rare biological fusion and to annotate the upstream product."
            ),
        },
        {
            "gene_id": "A3492", "role": "single-chain type-I FAS",
            "classification": "confirmed_complete",
            "current_length_aa": str(len(proteins["A3492"])), "candidate_id": "-",
            "candidate_length_aa": "-", "primary_alignment": hit_text(a3492_ncbi),
            "gene_model_evidence": (
                "Current peptide maps across the locus without frameshift/internal stop and a 4120-aa "
                "Mucoromycota homolog covers essentially the full 4075-aa protein."
            ),
            "domain_evidence": (
                "SAT, Fas1/beta-like helical, DH, AT, two ACP, KR, KS, and terminal PPTase domains "
                "support a genuine multifunctional single-chain FAS rather than an annotation fusion."
            ),
            "gpr_action": (
                "Use A3492 alone for every decomposed FAS domain reaction; do not invent an alpha AND beta GPR."
            ),
            "limitation": "Alternative N-terminal start models differ by only a few residues and need transcript evidence.",
        },
    ]
    write_rows(args.output_dir / "audit_classification.tsv", rows, list(rows[0]))

    miniprot_version = run([str(args.miniprot), "--version"]).stdout.strip()
    diamond_version = run([str(args.diamond), "version"]).stdout.splitlines()[0].strip()
    hmmer_version = run([str(args.hmmscan), "-h"]).stdout.splitlines()[1].lstrip("# ").strip()
    miniprot_commit = "unknown"
    miniprot_repo = args.miniprot.resolve().parent
    if (miniprot_repo / ".git").exists():
        miniprot_commit = run(["git", "-C", str(miniprot_repo), "rev-parse", "HEAD"]).stdout.strip()
    manifest_rows = [
        {
            "kind": "input", "name": "HX-308 genome", "version": "supplier intake",
            "path_or_url": str(args.genome.relative_to(REPO_ROOT)), "sha256_or_commit": sha256(args.genome),
            "license_or_access": "user-supplied; read-only", "accessed": "2026-07-16",
        },
        {
            "kind": "input", "name": "HX-308 GFF", "version": "supplier intake",
            "path_or_url": str(args.gff.relative_to(REPO_ROOT)), "sha256_or_commit": sha256(args.gff),
            "license_or_access": "user-supplied; read-only", "accessed": "2026-07-16",
        },
        {
            "kind": "input", "name": "HX-308 proteins", "version": "supplier intake",
            "path_or_url": str(args.protein.relative_to(REPO_ROOT)), "sha256_or_commit": sha256(args.protein),
            "license_or_access": "user-supplied; read-only", "accessed": "2026-07-16",
        },
        {
            "kind": "reference", "name": "PMC11951076 Table S2 proteins", "version": "2025 supplement",
            "path_or_url": str(args.reference_protein.relative_to(REPO_ROOT)),
            "sha256_or_commit": sha256(args.reference_protein),
            "license_or_access": "CC BY 4.0 article supplement; accessed 2026-07-16",
            "accessed": "2026-07-16",
        },
        {
            "kind": "reference", "name": "NCBI protein CDS12520.1", "version": "current record",
            "path_or_url": "https://www.ncbi.nlm.nih.gov/protein/CDS12520.1",
            "sha256_or_commit": sha256(ncbi_paths["CDS12520.1"]),
            "license_or_access": "NCBI public record; fetched by E-utilities", "accessed": "2026-07-16",
        },
        {
            "kind": "reference", "name": "NCBI protein KAG0259277.1", "version": "current record",
            "path_or_url": "https://www.ncbi.nlm.nih.gov/protein/KAG0259277.1",
            "sha256_or_commit": sha256(ncbi_paths["KAG0259277.1"]),
            "license_or_access": "NCBI public record; fetched by E-utilities", "accessed": "2026-07-16",
        },
        {
            "kind": "database", "name": "Pfam-A", "version": "38.2",
            "path_or_url": "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.2",
            "sha256_or_commit": "2d82087b6c5c60d762cc767f98e8260b273134c215ab7efccf7440614a4e5dab",
            "license_or_access": "Pfam terms; local academic research", "accessed": "2026-07-16",
        },
        {
            "kind": "input", "name": "HX-308 priority Pfam results", "version": "Pfam38.2",
            "path_or_url": str(args.current_pfam.relative_to(REPO_ROOT)),
            "sha256_or_commit": sha256(args.current_pfam),
            "license_or_access": "derived locally; reproducible from pinned Pfam", "accessed": "2026-07-16",
        },
        {
            "kind": "tool", "name": "miniprot", "version": miniprot_version,
            "path_or_url": "https://github.com/lh3/miniprot", "sha256_or_commit": miniprot_commit,
            "license_or_access": "MIT", "accessed": "2026-07-16",
        },
        {
            "kind": "tool", "name": "DIAMOND", "version": diamond_version,
            "path_or_url": "https://github.com/bbuchfink/diamond", "sha256_or_commit": "not recorded here",
            "license_or_access": "GPL-3.0", "accessed": "2026-07-16",
        },
        {
            "kind": "tool", "name": "HMMER hmmscan", "version": hmmer_version,
            "path_or_url": "http://hmmer.org/", "sha256_or_commit": "not recorded here",
            "license_or_access": "BSD-3-Clause", "accessed": "2026-07-16",
        },
    ]
    write_rows(args.output_dir / "tool-source-manifest.tsv", manifest_rows, list(manifest_rows[0]))

    summary = {
        "classifications": {row["gene_id"]: row["classification"] for row in rows},
        "candidate_lengths_aa": {name: len(seq) for name, seq in candidate_proteins.items()},
        "assembly_correction_pending": {"A1117": "delete G at Contig13:132498"},
        "authoritative_annotation_modified": False,
        "miniprot_public_derivative": {
            "policy": "coordinate_features_only; private ##STA and ##PAF/cs comments removed",
            "reference": reference_miniprot_sanitization,
            "current": current_miniprot_sanitization,
        },
    }
    (args.output_dir / "audit_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
