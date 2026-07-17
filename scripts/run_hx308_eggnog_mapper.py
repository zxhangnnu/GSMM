#!/usr/bin/env python3
"""Run stable eggNOG-mapper v2 against every HX-308 predicted protein."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path


EXPECTED_VERSION = "2.1.15"
EXPECTED_DB_VERSION = "5.0.2"
REQUIRED_DB_FILES = ("eggnog.db", "eggnog_proteins.dmnd", "eggnog.taxa.db", "eggnog.taxa.db.traverse.pkl")
MIRROR_ROOT = "http://eggnog5.embl.de/download/emapperdb-5.0.2"
DOWNLOADS = {
    "eggnog.db.gz": 6_776_977_123,
    "eggnog.taxa.tar.gz": 72_797_584,
    "eggnog_proteins.dmnd.gz": 5_208_806_170,
}


def executable(name: str, env_bin: Path | None) -> str:
    candidate = env_bin / name if env_bin else None
    if candidate and candidate.is_file():
        return str(candidate)
    found = shutil.which(name)
    if not found:
        raise FileNotFoundError(f"Cannot find {name}; create the pinned environment first")
    return found


def environment(env_bin: Path | None) -> dict[str, str]:
    result = os.environ.copy()
    if env_bin:
        result["PATH"] = f"{env_bin}:{result.get('PATH', '')}"
    return result


def run(command: list[str], log: Path | None = None, env_bin: Path | None = None) -> None:
    env = environment(env_bin)
    if log is None:
        subprocess.run(command, check=True, env=env)
        return
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8") as handle:
        handle.write("$ " + " ".join(command) + "\n")
        handle.flush()
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, env=env)


def fetch_database(data_dir: Path, env_bin: Path | None, log: Path) -> None:
    """Fetch from the working official eggnog5 mirror, with resume and size checks."""
    aria2 = executable("aria2c", env_bin)
    for filename, expected_size in DOWNLOADS.items():
        destination = data_dir / filename
        if not destination.is_file() or destination.stat().st_size != expected_size:
            run([
                aria2, "--continue=true", "--allow-overwrite=true",
                "--max-tries=0", "--retry-wait=2", "--timeout=60",
                "--max-connection-per-server=16", "--split=16", "--min-split-size=8M",
                "--file-allocation=none", f"--dir={data_dir}", f"--out={filename}",
                f"{MIRROR_ROOT}/{filename}",
            ], log, env_bin)
        if destination.stat().st_size != expected_size:
            raise RuntimeError(
                f"Incomplete {filename}: expected {expected_size}, got {destination.stat().st_size}"
            )
    if not (data_dir / "eggnog.db").is_file():
        run(["gzip", "-dk", str(data_dir / "eggnog.db.gz")], log, env_bin)
    if not (data_dir / "eggnog_proteins.dmnd").is_file():
        run(["gzip", "-dk", str(data_dir / "eggnog_proteins.dmnd.gz")], log, env_bin)
    if not (data_dir / "eggnog.taxa.db").is_file():
        run(["tar", "-xzf", str(data_dir / "eggnog.taxa.tar.gz"), "-C", str(data_dir)], log, env_bin)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def count_fasta_records(path: Path) -> int:
    with path.open(encoding="utf-8") as handle:
        return sum(line.startswith(">") for line in handle)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("download", "annotate", "all"))
    parser.add_argument("--proteins", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--env-bin", type=Path)
    parser.add_argument("--cpu", type=int, default=32)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()

    if not args.proteins.is_file():
        raise FileNotFoundError(args.proteins)
    args.data_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    log = args.output_dir / "eggnog_mapper.log"
    emapper = executable("emapper.py", args.env_bin)
    version = subprocess.check_output(
        [emapper, "--version"], text=True, stderr=subprocess.STDOUT,
        env=environment(args.env_bin),
    ).strip()
    if EXPECTED_VERSION not in version:
        raise RuntimeError(f"Expected eggNOG-mapper {EXPECTED_VERSION}, observed {version!r}")

    if args.action in {"download", "all"}:
        fetch_database(args.data_dir, args.env_bin, log)
    missing = [name for name in REQUIRED_DB_FILES if not (args.data_dir / name).is_file()]
    if missing:
        raise FileNotFoundError(f"eggNOG {EXPECTED_DB_VERSION} database incomplete: {missing}")

    if args.action in {"annotate", "all"}:
        command = [
            emapper, "-i", str(args.proteins), "--itype", "proteins",
            "-o", "hx308", "--output_dir", str(args.output_dir),
            "--data_dir", str(args.data_dir), "--cpu", str(args.cpu),
            "--sensmode", "very-sensitive", "--dmnd_iterate", "yes",
            "--tax_scope", "auto", "--target_orthologs", "all",
            "--go_evidence", "all", "--report_orthologs", "--md5",
        ]
        if args.resume:
            command.append("--resume")
        run(command, log, args.env_bin)

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "action": args.action,
        "annotation_completed": args.action in {"annotate", "all"},
        "software": "eggNOG-mapper",
        "software_version": EXPECTED_VERSION,
        "database": "eggNOG",
        "database_version": EXPECTED_DB_VERSION,
        "scope": "all 9,326 supplied HX-308 proteins; no prefilter by prior annotation",
        "proteins": str(args.proteins),
        "protein_query_count": count_fasta_records(args.proteins),
        "protein_sha256": sha256_file(args.proteins),
        "data_dir": str(args.data_dir),
        "output_dir": str(args.output_dir),
        "cpu": args.cpu,
        "command_log": str(log),
    }
    (args.output_dir / "run_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
