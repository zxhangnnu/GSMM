import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.annotation.full_ko_evidence import merge_full_ko_evidence, summarize_full_ko_evidence


def _write(path: Path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def test_full_union_preserves_disjoint_calls(tmp_path):
    consensus = tmp_path / "consensus.tsv"
    comparison = tmp_path / "comparison.tsv"
    _write(consensus, [
        "gene_id", "ko_id", "sources", "evidence_status", "supplier_gene_relationship",
        "gene_level_supplier_vs_kofam_conflict", "kofam_threshold", "kofam_score",
        "kofam_score_to_threshold", "kofam_e_value", "excluded_from_metabolic_gpr",
    ], [{
        "gene_id": "A0001", "ko_id": "K00001", "sources": "supplier",
        "evidence_status": "supplier_only", "supplier_gene_relationship": "",
        "gene_level_supplier_vs_kofam_conflict": "false", "kofam_threshold": "",
        "kofam_score": "", "kofam_score_to_threshold": "", "kofam_e_value": "",
        "excluded_from_metabolic_gpr": "false",
    }])
    _write(comparison, [
        "gene_id", "consensus_ko_ids", "eggnog_ko_ids", "shared_ko_ids",
        "eggnog_only_ko_ids", "consensus_only_ko_ids", "comparison_class",
    ], [{
        "gene_id": "A0001", "consensus_ko_ids": "K00001", "eggnog_ko_ids": "K00002",
        "shared_ko_ids": "", "eggnog_only_ko_ids": "K00002",
        "consensus_only_ko_ids": "K00001", "comparison_class": "disjoint_conflict",
    }])
    rows = merge_full_ko_evidence(consensus, comparison)
    assert {row["ko_id"] for row in rows} == {"K00001", "K00002"}
    assert all(row["disjoint_conflict"] == "true" for row in rows)
    assert {row["evidence_status"] for row in rows} == {
        "consensus_only_disjoint_conflict_candidate",
        "eggnog_only_disjoint_conflict_candidate",
    }
    assert summarize_full_ko_evidence(rows)["disjoint_conflict_genes"] == 1
