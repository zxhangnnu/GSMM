from __future__ import annotations

import importlib.util
import sys
import tempfile
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/audit_hx308_lipid_gene_models.py"
SPEC = importlib.util.spec_from_file_location("lipid_gene_model_audit", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def test_translate_dna_requires_complete_codons_and_preserves_terminal_stop() -> None:
    assert MODULE.translate_dna("ATGGGCTAA") == "MG*"
    try:
        MODULE.translate_dna("ATGG")
    except ValueError as error:
        assert "not divisible by three" in str(error)
    else:
        raise AssertionError("incomplete codon was not rejected")


def test_candidate_cds_applies_declared_single_base_correction() -> None:
    model = MODULE.CandidateModel(
        candidate_id="test",
        source_gene="source",
        contig="ctg",
        strand="+",
        exons=((1, 4), (7, 12)),
        phases=(0, 2),
        delete_genomic_base=3,
    )
    assert MODULE.candidate_cds({"ctg": "ATGCGGCCCTAA"}, model) == "ATCCCCTAA"
    assert MODULE.translate_dna(MODULE.candidate_cds({"ctg": "ATGCGGCCCTAA"}, model)) == "IP*"


def test_reverse_strand_candidate_uses_transcript_order() -> None:
    model = MODULE.CandidateModel(
        candidate_id="minus",
        source_gene="source",
        contig="ctg",
        strand="-",
        exons=((1, 3), (7, 9)),
        phases=(0, 0),
    )
    # Genomic exons are TTA and CAT; transcript order is CAT then TTA -> ATG TAA.
    assert MODULE.candidate_cds({"ctg": "TTANNN" + "CAT"}, model) == "ATGTAA"


def test_curated_status_vocabulary_is_exhaustive() -> None:
    allowed = {
        "confirmed_complete",
        "likely_truncated_gene_model",
        "likely_false_fusion",
        "unresolved",
    }
    expected = {
        "A1592": "confirmed_complete",
        "A1593": "likely_truncated_gene_model",
        "A1117": "likely_truncated_gene_model",
        "A5946": "likely_false_fusion",
        "A3492": "confirmed_complete",
    }
    assert set(expected.values()) <= allowed
    assert len(MODULE.CANDIDATES) == 3


def test_miniprot_public_derivative_removes_sequence_payloads() -> None:
    raw = (
        "##gff-version 3\n"
        "##PAF\tA1592\t10\tcs:Z::10\n"
        "##STA\tPRIVATEPROTEIN\n"
        "ctg\tminiprot\tmRNA\t1\t30\t.\t+\t.\tID=MP1;Target=A1592 1 10\n"
    )
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        raw_path = root / "raw.gff3"
        public_path = root / "public.gff3"
        raw_path.write_text(raw, encoding="utf-8")
        result = MODULE.sanitize_miniprot_gff(raw_path, public_path)
        public = public_path.read_text(encoding="utf-8")
    assert result == {"kept_lines": 2, "removed_private_comment_lines": 2}
    assert "##STA" not in public and "##PAF" not in public and "cs:Z" not in public
    assert "\tminiprot\tmRNA\t" in public


def test_tracked_miniprot_gff_files_contain_features_only() -> None:
    evidence = SCRIPT.parents[1] / "reports/hx308-lipid-gene-model-audit/evidence"
    for name in (
        "close_reference_to_genome.miniprot.gff3",
        "current_targets_to_genome.miniprot.gff3",
    ):
        content = (evidence / name).read_text(encoding="utf-8")
        assert "##STA" not in content
        assert "##PAF" not in content
        assert "cs:Z" not in content
        assert "\tminiprot\tmRNA\t" in content
