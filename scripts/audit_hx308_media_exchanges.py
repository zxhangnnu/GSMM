#!/usr/bin/env python3
"""Audit all iVS1191 exchanges/metabolite IDs against the current strict draft."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.media import (  # noqa: E402
    audit_exchange_models, seed_uncertainty_rows, write_json, write_tsv,
)
from gsmm.qa.sbml import sha256_file  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ivs-model", type=Path, required=True)
    parser.add_argument("--draft-model", type=Path, required=True)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--seed-uncertainties", type=Path, required=True)
    args = parser.parse_args()
    import cobra

    reference = cobra.io.read_sbml_model(str(args.ivs_model))
    draft = cobra.io.read_sbml_model(str(args.draft_model))
    rows, summary = audit_exchange_models(reference, draft)
    summary.update({
        "ivs_model": args.ivs_model.as_posix(),
        "ivs_model_sha256": sha256_file(args.ivs_model),
        "draft_model": args.draft_model.as_posix(),
        "draft_model_sha256": sha256_file(args.draft_model),
    })
    if summary["mapped_exchanges_missing_from_ivs"] or summary["mapped_exchanges_missing_from_draft"]:
        raise RuntimeError("At least one configured medium exchange is absent from a model")
    write_tsv(rows, args.inventory)
    write_tsv(seed_uncertainty_rows(), args.seed_uncertainties)
    write_json(summary, args.summary)


if __name__ == "__main__":
    main()
