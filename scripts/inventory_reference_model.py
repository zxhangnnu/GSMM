#!/usr/bin/env python3
"""Generate a structural and provenance inventory for an SBML reference model."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.reference_models.inventory import inventory_sbml, write_inventory  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--model-id", required=True)
    parser.add_argument("--source-url", required=True)
    parser.add_argument("--accessed", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    inventory = inventory_sbml(
        args.model, model_id=args.model_id, source_url=args.source_url, accessed=args.accessed
    )
    write_inventory(inventory, args.output)
    print(
        f"{args.model_id}: {inventory['reactions']} reactions, "
        f"{inventory['metabolites']} metabolites, "
        f"{inventory['gene_products_or_rule_tokens']} genes"
    )


if __name__ == "__main__":
    main()
