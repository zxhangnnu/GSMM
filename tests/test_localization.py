from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.localization import (  # noqa: E402
    map_wolf_compartment,
    lipid_candidate_rows,
    merge_wolf_fallback,
    merge_tmbed_chunks,
    parse_tmbed,
    parse_wolfpsort,
    read_fasta,
    summarize_tmbed_labels,
    merge_tmbed_batch_outputs,
    split_fasta_balanced,
    write_sanitized_and_chunked_fasta,
    write_wolf_fallback_chunks,
)


class LocalizationTests(unittest.TestCase):
    def test_fasta_sanitization_and_overlap_chunking(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source.fa"
            source.write_text(">A1 description\nABCDEFGHIJKL\n>A2\nMXX*\n", encoding="utf-8")
            records = read_fasta(source)
            rows = write_sanitized_and_chunked_fasta(
                records, root / "clean.fa", root / "chunks.fa", root / "chunks.tsv",
                max_chunk_length=8, overlap=2,
            )
            self.assertEqual([row["chunk_id"] for row in rows], [
                "A1__chunk001_1_8", "A1__chunk002_5_12", "A2",
            ])
            self.assertEqual(
                (root / "clean.fa").read_text(),
                ">A1\nABCDEFGHIJKL\n>A2\nMXX\n",
            )

    def test_wolf_parser_and_compartment_mapping(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "wolf.txt"
            path.write_text(
                "# k used for kNN is: 27\nA1 mito 15.5, cyto_mito 12.5, cyto 4\n",
                encoding="utf-8",
            )
            result = parse_wolfpsort(path)["A1"]
            self.assertEqual(result["wolf_primary_compartment"], "mitochondrion")
            self.assertEqual(map_wolf_compartment("cyto_pero"), "cytosol|peroxisome")

    def test_wolf_fallback_chunking_and_weighted_merge(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            records = [{"gene_id": "A1", "description": "A1", "sequence": "A" * 10}]
            rows = write_wolf_fallback_chunks(
                records, {"A1"}, root / "chunks.fa", root / "chunks.tsv", max_chunk_length=6,
            )
            self.assertEqual([row["chunk_length"] for row in rows], ["6", "4"])
            chunks = {
                rows[0]["chunk_id"]: {"wolf_all_scores": "mito:10;cyto:2"},
                rows[1]["chunk_id"]: {"wolf_all_scores": "cyto:10;mito:2"},
            }
            merged = merge_wolf_fallback({}, rows, chunks)["A1"]
            self.assertEqual(merged["wolf_primary_raw"], "mito")
            self.assertEqual(merged["wolf_fallback_chunked"], "true")

    def test_tmbed_parser_summary_and_chunk_merge(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "tmbed.pred"
            path.write_text(
                ">A1__chunk001_1_8\nABCDEFGH\nSSS..HHH\n"
                ">A1__chunk002_5_12\nEFGHIJKL\nSS....hh\n",
                encoding="utf-8",
            )
            chunks = parse_tmbed(path)
            rows = [
                {"chunk_id": "A1__chunk001_1_8", "gene_id": "A1", "start_1based": "1", "end_1based": "8", "protein_length": "12", "chunked": "true", "sequence_sha256": "x"},
                {"chunk_id": "A1__chunk002_5_12", "gene_id": "A1", "start_1based": "5", "end_1based": "12", "protein_length": "12", "chunked": "true", "sequence_sha256": "y"},
            ]
            merged = merge_tmbed_chunks(rows, chunks)["A1"]
            self.assertEqual(merged["tmbed_signal_peptide"], "true")
            self.assertEqual(merged["tmbed_alpha_tm_count"], "2")
            self.assertEqual(merged["tmbed_chunked"], "true")
            self.assertEqual(merged["tmbed_orientation_reliable"], "false")
            direct = summarize_tmbed_labels("SSS..HHH..bbb")
            self.assertEqual(direct["tmbed_alpha_tm_segments"], "6-8:inside_to_outside")
            self.assertEqual(direct["tmbed_beta_tm_segments"], "11-13:outside_to_inside")

    def test_balanced_split_and_checked_batch_merge(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            records = [
                {"gene_id": "A1", "description": "A1", "sequence": "AAAA"},
                {"gene_id": "A2", "description": "A2", "sequence": "MMMMMM"},
                {"gene_id": "A3", "description": "A3", "sequence": "GG"},
            ]
            manifest = split_fasta_balanced(records, root / "batches", batch_count=2)
            self.assertEqual(sum(int(row["protein_chunk_count"]) for row in manifest), 3)
            outputs = []
            for row in manifest:
                source_records = read_fasta(Path(row["fasta_path"]))
                output = Path(row["fasta_path"]).with_suffix(".pred")
                output.write_text("".join(
                    f">{record['gene_id']}\n{record['sequence']}\n{'.' * len(record['sequence'])}\n"
                    for record in source_records
                ), encoding="utf-8")
                outputs.append(output)
            merged = root / "merged.pred"
            merge_tmbed_batch_outputs(records, outputs, merged)
            self.assertEqual(list(parse_tmbed(merged)), ["A1", "A2", "A3"])

    def test_lipid_candidates_keep_forced_orfc_and_partial_evidence(self) -> None:
        common_prediction = {
            "protein_length": "100",
            "contains_unknown_residue": "false",
            "wolf_primary_raw": "cyto",
            "wolf_primary_compartment": "cytosol",
            "wolf_primary_score": "20",
            "tmbed_signal_peptide": "false",
            "tmbed_alpha_tm_count": "0",
            "tmbed_alpha_tm_segments": "",
            "tmbed_beta_tm_count": "0",
            "tmbed_multipass": "false",
            "tmbed_chunked": "false",
        }
        integrated = [
            {"gene_id": "A1117", **common_prediction},
            {"gene_id": "A2", **common_prediction},
        ]
        annotations = {
            "A1117": {"GeneID": "A1117", "chromosome": "C1", "start": "1", "end": "300", "strand": "+"},
            "A2": {
                "GeneID": "A2", "chromosome": "C1", "start": "400", "end": "700", "strand": "+",
                "Swissprot_Annotation": "fatty acid desaturase, partial",
            },
        }
        rows = lipid_candidate_rows(
            integrated,
            annotations,
            forced_roles={"A1117": "PUFA_synthase_ORF-C_high_confidence_homolog"},
        )
        by_id = {row["gene_id"]: row for row in rows}
        self.assertEqual(by_id["A1117"]["lipid_categories"], "pufa_synthase")
        self.assertEqual(
            by_id["A1117"]["priority_role"],
            "PUFA_synthase_ORF-C_high_confidence_homolog",
        )
        self.assertIn("elongase_desaturase", by_id["A2"]["lipid_categories"])
        self.assertEqual(
            by_id["A2"]["integrity_flags"],
            "reference_annotation_mentions_partial",
        )


if __name__ == "__main__":
    unittest.main()
