#!/usr/bin/env python3
"""Build a standalone evidence-gated patch for three-model-external chemistry."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.external_chemistry_patch import (  # noqa: E402
    build_external_chemistry_patch,
    write_patch_bundle,
    write_patch_report,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--audit",
        type=Path,
        default=(
            ROOT
            / "reports/hx308-reaction-resources/"
            "external_kegg_chemistry_audit.tsv"
        ),
    )
    parser.add_argument(
        "--union-model",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/model/stage1_multireference_union/"
            "iHX308_GEM_v0_1_multireference_union_draft.xml"
        ),
    )
    parser.add_argument(
        "--modelseed-root",
        type=Path,
        default=(
            ROOT / "data/external/hx308/reaction-resources/modelseed/v1.1.2"
        ),
    )
    parser.add_argument(
        "--full-ko-evidence",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv"
        ),
    )
    parser.add_argument(
        "--full-kegg-mapping",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/annotation/"
            "hx308_gene_ko_full_kegg_mapping.tsv"
        ),
    )
    parser.add_argument(
        "--interpro-evidence",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/annotation/interpro109.0/"
            "hx308_all_proteins_gene_evidence.tsv"
        ),
    )
    parser.add_argument(
        "--localization",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/localization/"
            "hx308_localization_topology.tsv"
        ),
    )
    parser.add_argument(
        "--lipid-priority",
        type=Path,
        default=ROOT / "config/hx308_lipid_priority_genes.tsv",
    )
    parser.add_argument(
        "--swissprot",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv"
        ),
    )
    parser.add_argument(
        "--targeted-gene-model-audit",
        type=Path,
        default=(
            ROOT / "reports/hx308-lipid-gene-model-audit/audit_classification.tsv"
        ),
    )
    parser.add_argument(
        "--rhea-reactions",
        type=Path,
        default=(
            ROOT
            / "data/external/hx308/reaction-resources/rhea/141/"
            "rhea-reactions.txt.gz"
        ),
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=(
            ROOT
            / "data/processed/hx308/model/external_chemistry_patch"
        ),
    )
    parser.add_argument(
        "--report-directory",
        type=Path,
        default=(
            ROOT
            / "reports/hx308-reaction-resources/external-chemistry-patch"
        ),
    )
    args = parser.parse_args()
    inputs = {
        "external_chemistry_audit": args.audit,
        "three_model_union": args.union_model,
        "full_ko_evidence": args.full_ko_evidence,
        "full_kegg_mapping": args.full_kegg_mapping,
        "interpro_evidence": args.interpro_evidence,
        "localization_topology": args.localization,
        "lipid_priority": args.lipid_priority,
        "swissprot_homology": args.swissprot,
        "targeted_gene_model_audit": args.targeted_gene_model_audit,
        "rhea_reactions": args.rhea_reactions,
        "modelseed_tag": args.modelseed_root / "tag.json",
    }
    missing = [key for key, path in inputs.items() if not path.is_file()]
    if missing:
        raise SystemExit(f"Missing patch inputs: {missing}")
    outputs = build_external_chemistry_patch(
        audit_path=args.audit,
        union_model_path=args.union_model,
        modelseed_root=args.modelseed_root,
        full_ko_evidence_path=args.full_ko_evidence,
        full_kegg_mapping_path=args.full_kegg_mapping,
        interpro_evidence_path=args.interpro_evidence,
        localization_path=args.localization,
        lipid_priority_path=args.lipid_priority,
        swissprot_path=args.swissprot,
        targeted_gene_model_audit_path=args.targeted_gene_model_audit,
        rhea_reactions_path=args.rhea_reactions,
    )
    summary = write_patch_bundle(
        output_directory=args.output_directory,
        patch=outputs[0],
        adjudication=outputs[1],
        reaction_patch=outputs[2],
        metabolite_patch=outputs[3],
        gpr_patch=outputs[4],
        rhea_crosswalk=outputs[5],
        summary=outputs[6],
        input_paths=inputs,
    )
    write_patch_report(
        report_directory=args.report_directory,
        output_directory=args.output_directory,
        summary=summary,
        reaction_patch=outputs[2],
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
