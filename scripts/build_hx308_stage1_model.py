#!/usr/bin/env python3
"""Build an evidence-gated HX-308 Stage 1 model from the iVS1191 scaffold."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.model_build.annotations import AnnotationEvidencePaths  # noqa: E402
from gsmm.model_build.stage1 import BuildInputError, build_stage1_model  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scaffold", type=Path, default=REPO_ROOT / "data/external/hx308/reference_models/models/iVS1191.xml")
    parser.add_argument("--protein", type=Path, default=REPO_ROOT / "data/raw/hx308/intake/02_genome_annotation/HX.308.pep")
    parser.add_argument("--accepted-decisions", type=Path, default=REPO_ROOT / "config/hx308_stage1_accepted_gpr_decisions.tsv")
    parser.add_argument("--lipid-overrides", type=Path, default=REPO_ROOT / "config/hx308_stage1_lipid_overrides.tsv")
    parser.add_argument("--dependencies", type=Path, default=REPO_ROOT / "config/hx308_stage1_enzyme_dependencies.tsv")
    parser.add_argument("--aliases", type=Path, default=REPO_ROOT / "config/hx308_stage1_gene_aliases.tsv")
    parser.add_argument("--media-mapping", type=Path, default=REPO_ROOT / "config/hx308_stage1_media_exchange_mapping.tsv")
    parser.add_argument("--output-directory", type=Path, required=True)
    parser.add_argument("--model-id", default="iHX308_GEM_v0_1_draft")
    parser.add_argument("--biomass-reaction-id", default="biomass")
    parser.add_argument("--medium-id")
    parser.add_argument("--expected-gene-count", type=int, default=9326)
    parser.add_argument(
        "--ko-consensus",
        type=Path,
        default=REPO_ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_evidence.tsv",
    )
    parser.add_argument(
        "--swissprot-homology",
        type=Path,
        default=REPO_ROOT / "data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv",
    )
    parser.add_argument(
        "--eggnog-annotations",
        type=Path,
        default=(
            REPO_ROOT
            / "data/processed/hx308/annotation/eggnog_v2_1_15_ram_final/"
            "hx308.emapper.annotations"
        ),
    )
    parser.add_argument(
        "--localization-topology",
        type=Path,
        default=(
            REPO_ROOT
            / "data/processed/hx308/localization/hx308_localization_topology.tsv"
        ),
    )
    parser.add_argument(
        "--reaction-candidates",
        type=Path,
        default=(
            REPO_ROOT
            / "data/processed/hx308/reaction_mapping/hx308_full_reaction_candidates.tsv"
        ),
    )
    parser.add_argument(
        "--without-annotation-enrichment",
        action="store_true",
        help="Build without evidence metadata; intended only for isolated tests/comparisons.",
    )
    args = parser.parse_args()
    annotation_evidence = None
    if not args.without_annotation_enrichment:
        annotation_evidence = AnnotationEvidencePaths(
            ko_consensus=args.ko_consensus,
            swissprot_homology=args.swissprot_homology,
            eggnog_annotations=args.eggnog_annotations,
            localization_topology=args.localization_topology,
            reaction_candidates=args.reaction_candidates,
        )
    try:
        card = build_stage1_model(
            scaffold_path=args.scaffold,
            protein_fasta=args.protein,
            decisions_path=args.accepted_decisions,
            lipid_overrides_path=args.lipid_overrides,
            dependencies_path=args.dependencies,
            aliases_path=args.aliases,
            media_path=args.media_mapping,
            output_directory=args.output_directory,
            model_id=args.model_id,
            biomass_reaction_id=args.biomass_reaction_id,
            selected_medium=args.medium_id,
            expected_gene_count=args.expected_gene_count,
            annotation_evidence=annotation_evidence,
        )
    except BuildInputError as error:
        print(f"BUILD REFUSED: {error}", file=sys.stderr)
        raise SystemExit(2)
    print(
        f"Built {card['model_id']}: {card['accepted_gpr_reaction_count']} accepted GPR reactions; "
        f"structural QA={card['structural_qa']}"
    )


if __name__ == "__main__":
    main()
