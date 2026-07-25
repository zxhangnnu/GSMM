from __future__ import annotations

import tempfile
import unittest
import sys
import importlib.util
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.annotation.hondaea_orthology import (
    DiamondHit,
    accepted_reference_rows,
    classify_hx308_to_hondaea,
    normalize_uniprot_identifier,
    read_diamond_hits,
)

BUILD_SPEC = importlib.util.spec_from_file_location(
    "build_hx308_hondaea_orthology",
    REPO_ROOT / "scripts/build_hx308_hondaea_orthology.py",
)
assert BUILD_SPEC is not None and BUILD_SPEC.loader is not None
BUILD_MODULE = importlib.util.module_from_spec(BUILD_SPEC)
BUILD_SPEC.loader.exec_module(BUILD_MODULE)


def hit(
    query: str,
    subject: str,
    *,
    identity: float = 100.0,
    length: int = 4,
    qlen: int = 4,
    slen: int = 4,
    bitscore: float = 100.0,
) -> DiamondHit:
    return DiamondHit(
        query, subject, identity, length, 0, 0, 1, length, 1, length,
        1e-20, bitscore, qlen, slen,
    )


class HondaeaOrthologyTests(unittest.TestCase):
    def test_normalizes_uniprot_fasta_identifier(self) -> None:
        self.assertEqual(
            normalize_uniprot_identifier("tr|A0A2R5G2F8|A0A2R5G2F8_9STRA"),
            "A0A2R5G2F8",
        )

    def test_reads_fourteen_column_diamond_and_keeps_best_pair_hsp(self) -> None:
        low = "A1\ttr|U1|X\t90\t4\t0\t0\t1\t4\t1\t4\t1e-10\t50\t4\t4\n"
        high = "A1\ttr|U1|X\t100\t4\t0\t0\t1\t4\t1\t4\t1e-20\t100\t4\t4\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hits.tsv"
            path.write_text(low + high, encoding="utf-8")
            rows = read_diamond_hits(path, normalize_subject_uniprot=True)
        self.assertEqual(len(rows["A1"]), 1)
        self.assertEqual(rows["A1"][0].subject, "U1")
        self.assertEqual(rows["A1"][0].bitscore, 100.0)

    def test_classifies_sequence_identical_unique_rbh(self) -> None:
        rows = classify_hx308_to_hondaea(
            {"A1": "MAAA"},
            {"U1": "MAAA"},
            {"A1": [hit("A1", "U1")]},
            {"U1": [hit("U1", "A1")]},
            {"U1": {
                "Gene Names": "FCC1311_1",
                "Protein names": "enzyme",
                "Organism (ID)": "2315210",
            }},
        )
        self.assertEqual(
            rows[0]["evidence_class"], "full_length_sequence_identical_rbh"
        )
        self.assertEqual(rows[0]["hondaea_orf_id"], "FCC1311_1")
        self.assertEqual(list(accepted_reference_rows(rows)), ["A1"])

    def test_does_not_accept_ambiguous_nonreciprocal_hit(self) -> None:
        rows = classify_hx308_to_hondaea(
            {"A1": "MAAA"},
            {"U1": "MAAA", "U2": "MAAA"},
            {"A1": [
                hit("A1", "U1", bitscore=100.0),
                hit("A1", "U2", bitscore=99.0),
            ]},
            {"U1": [hit("U1", "A2")]},
            {},
        )
        self.assertEqual(
            rows[0]["evidence_class"], "ambiguous_near_best_or_tied"
        )
        self.assertEqual(accepted_reference_rows(rows), {})

    def test_rejects_forward_near_best_competitor_despite_raw_rbh(self) -> None:
        rows = classify_hx308_to_hondaea(
            {"A1": "MAAA"},
            {"U1": "MAAA", "U2": "MTTT"},
            {"A1": [
                hit("A1", "U1", bitscore=100.0),
                hit("A1", "U2", bitscore=96.0),
            ]},
            {"U1": [hit("U1", "A1", bitscore=100.0)]},
            {},
        )
        self.assertEqual(
            rows[0]["evidence_class"], "ambiguous_near_best_or_tied"
        )
        self.assertEqual(rows[0]["reciprocal_best"], "false")
        self.assertEqual(accepted_reference_rows(rows), {})

    def test_rejects_reverse_near_best_competitor_despite_raw_rbh(self) -> None:
        rows = classify_hx308_to_hondaea(
            {"A1": "MAAA", "A2": "MTTT"},
            {"U1": "MAAA"},
            {
                "A1": [hit("A1", "U1", bitscore=100.0)],
                "A2": [hit("A2", "U1", bitscore=96.0)],
            },
            {"U1": [
                hit("U1", "A1", bitscore=100.0),
                hit("U1", "A2", bitscore=96.0),
            ]},
            {},
        )
        by_gene = {row["hx308_gene_id"]: row for row in rows}
        self.assertEqual(
            by_gene["A1"]["evidence_class"], "ambiguous_near_best_or_tied"
        )
        self.assertEqual(by_gene["A1"]["reverse_near_best_count"], 2)
        self.assertEqual(accepted_reference_rows(rows), {})

    def test_frozen_source_hash_mismatch_is_fatal(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "source.faa"
            path.write_text(">A\nMAAA\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                BUILD_MODULE.require_sha256(path, "0" * 64, "test source")

    def test_memote_metadata_must_match_exact_output_model(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            metadata = root / "run_metadata.json"
            scorecard = root / "memote_scorecard.tsv"
            metadata.write_text(
                json.dumps({
                    "model_sha256": "a" * 64,
                    "versions": {"memote": "0.17.0"},
                    "memote_total_score": 0.9,
                }),
                encoding="utf-8",
            )
            scorecard.write_text(
                "scope\tidentifier\tparameter\tresult\tmetric\tscore\ttitle\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "stale"):
                BUILD_MODULE.load_bound_memote_summary(
                    "b" * 64, metadata, scorecard
                )


if __name__ == "__main__":
    unittest.main()
