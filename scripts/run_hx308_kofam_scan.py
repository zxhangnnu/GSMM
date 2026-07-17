#!/usr/bin/env python3
"""Run KofamScan on the complete HX-308 protein set."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--exec-annotation", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--ko-list", type=Path, required=True)
    parser.add_argument("--ruby-bin", type=Path, required=True)
    parser.add_argument("--hmmer-bin", type=Path, required=True)
    parser.add_argument("--parallel-bin", type=Path, required=True)
    parser.add_argument("--cpu", type=int, default=16)
    parser.add_argument("--tmp-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.tmp_dir.mkdir(parents=True, exist_ok=True)
    env_path = f"{args.ruby_bin}:{args.hmmer_bin}:{args.parallel_bin}"
    command = [
        str(args.exec_annotation), "--profile", str(args.profile), "--ko-list", str(args.ko_list),
        "--cpu", str(args.cpu), "--tmp-dir", str(args.tmp_dir), "--format", "detail-tsv",
        "-o", str(args.output), str(args.proteins),
    ]
    subprocess.run(["/usr/bin/env", f"PATH={env_path}:/usr/bin:/bin", *command], check=True)


if __name__ == "__main__":
    main()
