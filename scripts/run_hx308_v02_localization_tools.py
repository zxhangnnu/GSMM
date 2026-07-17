#!/usr/bin/env python3
"""Prepare or run licensed iHX308 v0.2 localization tools outside Git."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gsmm.model_build.v02_localization_runtime import (  # noqa: E402
    RUNTIME_ENV,
    TOOL_SPECS,
    environment_health,
    normalize_results,
    prepare_batches,
    resolve_runtime,
    run_tool,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "prepare", "run", "normalize"))
    parser.add_argument("--tool", choices=tuple(TOOL_SPECS))
    parser.add_argument(
        "--runtime", type=Path,
        help=f"External runtime root; defaults to ${RUNTIME_ENV}",
    )
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--gpus", default="0", help="Comma-separated CUDA device IDs")
    parser.add_argument("--no-resume", action="store_true")
    parser.add_argument(
        "--destination", type=Path,
        help="Normalized TSV destination; defaults to the tracked source-results directory",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.action != "check" and not args.tool:
        print("ERROR: --tool is required for prepare/run/normalize", file=sys.stderr)
        return 2
    try:
        runtime = resolve_runtime(ROOT, args.runtime)
        if args.action == "check":
            payload = environment_health(runtime)
        elif args.action == "prepare":
            payload = prepare_batches(ROOT, runtime, args.tool)
        elif args.action == "run":
            payload = {
                "tool_id": args.tool,
                "batches": run_tool(
                    ROOT, runtime, args.tool, jobs=args.jobs,
                    gpus=tuple(item.strip() for item in args.gpus.split(",") if item.strip()),
                    resume=not args.no_resume,
                ),
            }
        else:
            destination = args.destination or (
                ROOT / "reports/hx308-v02-localization/source-results" / f"{args.tool}.tsv"
            )
            payload = normalize_results(ROOT, runtime, args.tool, destination)
    except (FileNotFoundError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
