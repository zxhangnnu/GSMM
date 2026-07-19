from __future__ import annotations

import csv
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.intake.v03_omics import (
    KEGG_FIELDS, _metabolomics_scope_rows, filter_and_profile_metabolomics,
    parse_group_file, verify_fastq_digests,
)


class V03OmicsIntakeTests(unittest.TestCase):
    def test_fastq_digest_verification_binds_file_sidecar_and_sha256(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "reads.fastq.gz"
            payload = b"frozen-fastq-payload"
            path.write_bytes(payload)
            expected_md5 = hashlib.md5(payload).hexdigest()  # noqa: S324
            expected_sha256 = hashlib.sha256(payload).hexdigest()
            path.with_name(path.name + ".md5").write_text(
                f"{expected_md5}  {path.name}\n", encoding="utf-8"
            )
            verify_fastq_digests(path, expected_md5, expected_sha256)
            path.write_bytes(payload + b"-tampered")
            with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
                verify_fastq_digests(path, expected_md5, expected_sha256)

    def test_group_parser_rejects_duplicate_sample(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "group.txt"
            path.write_text("A1\tA\nA1\tA\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                parse_group_file(path)

    def test_scope_rejects_incorrect_A_B_C_group_assignment(self) -> None:
        scope = {
            "condition": {"genotype": "wild_type"},
            "metabolomics": {
                "included_group": "A",
                "included_samples": ["A1", "A2", "A3"],
                "excluded_groups": ["B", "C"],
                "excluded_samples": ["B1", "B2", "B3", "C1", "C2", "C3"],
                "exclusion_reason": "engineered",
            },
        }
        wrong = {
            "A1": "B", "A2": "A", "A3": "A", "B1": "B", "B2": "B", "B3": "B",
            "C1": "C", "C2": "C", "C3": "C",
        }
        with self.assertRaisesRegex(ValueError, "A1 is not in group A"):
            _metabolomics_scope_rows(scope, wrong)

    def test_metabolomics_derivatives_keep_only_A_and_split_compound_ids(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "metabolomics/features.tsv"
            source.parent.mkdir(parents=True)
            fields = [
                "ID", "Name", "score", "Level", "MS1_name", "m/z", "RT [s]",
                "A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2", "C3",
                "CAS", "Kegg_ID", "Class_I", "Class_II", "Formula",
            ]
            rows = [
                ["F1", "one", "3", "level1", "", "1", "2", "10", "20", "30",
                 "99", "99", "99", "88", "88", "88", "", "C00001", "", "", "H2O"],
                ["F2", "two", "2", "level2", "", "2", "3", "1000", "1000", "1000",
                 "77", "77", "77", "66", "66", "66", "", "D04140|C21876", "", "", "X"],
            ]
            with source.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(fields)
                writer.writerows(rows)
            scope = {
                "metabolomics": {
                    "canonical_feature_table": "metabolomics/features.tsv",
                    "included_samples": ["A1", "A2", "A3"],
                    "excluded_samples": ["B1", "B2", "B3", "C1", "C2", "C3"],
                    "quantitation_type": "relative_untargeted_peak_intensity",
                    "analysis_role": "relative_only",
                    "qc_sample_status": "none",
                    "internal_standard_status": "unknown",
                }
            }
            processed = root / "processed"
            profile, qc = filter_and_profile_metabolomics(scope, root, processed)
            derivative = processed / "metabolomics/wt48_features.tsv"
            with derivative.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                self.assertEqual(len(list(reader)), 2)
                self.assertFalse(
                    {"B1", "B2", "B3", "C1", "C2", "C3"}
                    & set(reader.fieldnames or ())
                )
            with (processed / "metabolomics/wt48_kegg_feature_evidence.tsv").open(
                encoding="utf-8", newline="",
            ) as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                kegg_rows = list(reader)
                self.assertEqual(tuple(reader.fieldnames or ()), KEGG_FIELDS)
            self.assertEqual({row["kegg_compound_id"] for row in kegg_rows}, {"C00001", "C21876"})
            self.assertEqual(profile["feature_rows"], 2)
            self.assertTrue(any(row["check_id"] == "MET009" for row in qc))


class V03OmicsGeneratedArtifactTests(unittest.TestCase):
    def test_frozen_scope_and_manifests_are_current(self) -> None:
        summary = json.loads(
            (REPO_ROOT / "reports/hx308-v03-omics-intake/summary.json").read_text(
                encoding="utf-8"
            )
        )
        self.assertEqual(summary["scope_gate"]["derivative_column_gate"], "PASS")
        self.assertEqual(summary["metabolomics"]["feature_rows"], 7479)
        self.assertEqual(summary["metabolomics"]["kegg_annotated_feature_n"], 438)
        self.assertEqual(summary["metabolomics"]["distinct_kegg_compound_n"], 425)

        with (REPO_ROOT / "config/hx308_v03_sample_sheet.tsv").open(
            encoding="utf-8", newline="",
        ) as handle:
            included = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(
            {row["sample_id"] for row in included},
            {
                "HX308_WT_48H_R2", "HX308_WT_48H_R3",
                "HX308_WT_48H_A1", "HX308_WT_48H_A2", "HX308_WT_48H_A3",
            },
        )

        with (REPO_ROOT / "config/hx308_v03_sample_scope.tsv").open(
            encoding="utf-8", newline="",
        ) as handle:
            scope_rows = list(csv.DictReader(handle, delimiter="\t"))
        excluded = {row["source_sample_id"] for row in scope_rows if row["inclusion_status"] == "excluded"}
        self.assertEqual(excluded, {"B1", "B2", "B3", "C1", "C2", "C3"})

        with (REPO_ROOT / "reports/hx308-v03-omics-intake/raw_file_manifest.tsv").open(
            encoding="utf-8", newline="",
        ) as handle:
            file_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(file_rows), 137)
        self.assertTrue(all(not row["relative_path"].startswith("/") for row in file_rows))
        self.assertTrue(all(len(row["sha256"]) == 64 for row in file_rows))


if __name__ == "__main__":
    unittest.main()
