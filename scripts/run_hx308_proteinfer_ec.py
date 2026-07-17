#!/usr/bin/env python3
"""Run one pinned ProteInfer EC ensemble element without downloading GO/Pfam."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PROTEINFER = ROOT / "data/external/hx308/enzyme-function-prediction/proteinfer"
sys.path.insert(0, str(PROTEINFER))

import inference  # noqa: E402
import proteinfer  # noqa: E402
import utils  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument(
        "--model-cache", type=Path,
        default=PROTEINFER / "cached_models",
    )
    args = parser.parse_args()
    model_url = utils.OSS_EC_ZIPPED_MODELS_URLS[0]
    model_dir = args.model_cache / Path(model_url).name.replace(".tar.gz", "")
    inferrer = inference.Inferrer(str(model_dir), use_tqdm=True)
    input_df = proteinfer.input_text_to_df(
        proteinfer.parse_input_to_text(str(args.fasta))
    )
    predictions = inference.get_preds_at_or_above_threshold(
        input_df, [inferrer], args.threshold
    )
    predictions["label_description"] = (
        "ProteInfer_EC_single_random_split_ensemble_element_13703966"
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    predictions.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
