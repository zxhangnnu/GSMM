#!/usr/bin/env python3
"""Build the conventional high-recall Stage 1 layer outside three references."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.conventional_external_draft import (  # noqa: E402
    build_conventional_external_draft,
    write_draft_bundle,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-directory", type=Path,
        default=ROOT / "data/processed/hx308/model/conventional_external_draft",
    )
    parser.add_argument(
        "--union-model", type=Path,
        default=ROOT / "data/processed/hx308/model/stage1_multireference_union/iHX308_GEM_v0_1_multireference_union_draft.xml",
    )
    args = parser.parse_args()
    inputs = {
        "external_chemistry_audit": ROOT / "reports/hx308-reaction-resources/external_kegg_chemistry_audit.tsv",
        "three_model_union": args.union_model,
        "full_kegg_mapping": ROOT / "data/processed/hx308/annotation/hx308_gene_ko_full_kegg_mapping.tsv",
        "localization": ROOT / "data/processed/hx308/localization/hx308_localization_topology.tsv",
        "kofam_ko_list": ROOT / "data/external/hx308/kofam/2026-06-01/ko_list",
        "rhea_reactions": ROOT / "data/external/hx308/reaction-resources/rhea/141/rhea-reactions.txt.gz",
        "modelseed_tag": ROOT / "data/external/hx308/reaction-resources/modelseed/v1.1.2/tag.json",
        "curated_reaction_patch": ROOT / "data/processed/hx308/model/external_chemistry_patch/reaction_patch.tsv",
    }
    missing = [key for key, path in inputs.items() if not path.is_file()]
    if missing:
        raise SystemExit(f"Missing conventional draft inputs: {missing}")
    outputs = build_conventional_external_draft(
        audit_path=inputs["external_chemistry_audit"],
        union_model_path=inputs["three_model_union"],
        modelseed_root=ROOT / "data/external/hx308/reaction-resources/modelseed/v1.1.2",
        full_kegg_mapping_path=inputs["full_kegg_mapping"],
        localization_path=inputs["localization"],
        kofam_ko_list_path=inputs["kofam_ko_list"],
        rhea_reactions_path=inputs["rhea_reactions"],
        curated_reaction_patch_path=inputs["curated_reaction_patch"],
    )
    summary = write_draft_bundle(
        output_directory=args.output_directory,
        patch=outputs[0], reaction_ledger=outputs[1],
        metabolite_ledger=outputs[2], gpr_ledger=outputs[3],
        rhea_crosswalk=outputs[4], summary=outputs[5], input_paths=inputs,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
