"""Run licensed iHX308 v0.2 localization tools outside the repository.

The portable packages and their license files are intentionally never copied into
the repository.  This module prepares deterministic batches from the frozen
proteome and runs each tool in its separately mapped external environment.
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import json
import os
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

from gsmm.annotation.localization import read_fasta


PROTEIN_COUNT = 9326
RUNTIME_ENV = "GSMM_LICENSED_LOCALIZATION_RUNTIME"
INPUT_FASTA = Path("data/interim/hx308/localization/hx308_proteins.sanitized.fasta")
TOPOLOGY = Path("data/processed/hx308/localization/hx308_localization_topology.tsv")


@dataclass(frozen=True)
class ToolSpec:
    tool_id: str
    environment_id: str
    batch_limit: int
    output_name: str


TOOL_SPECS = {
    "deeploc-fast": ToolSpec(
        "deeploc-fast", "deeploc21-default-cuda126-overlay", 500, "results_*.csv"
    ),
    "deeploc-accurate": ToolSpec(
        "deeploc-accurate", "deeploc21-default-cuda126-overlay", 500, "results_*.csv"
    ),
    "deeploc-accurate-delta": ToolSpec(
        "deeploc-accurate-delta", "deeploc21-default-cuda126-overlay", 500,
        "results_*.csv",
    ),
    "targetp": ToolSpec(
        "targetp", "targetp20-linux-x86_64-native", 5000, "summary.targetp2"
    ),
    "targetp-long": ToolSpec(
        "targetp-long", "targetp20-linux-x86_64-native", 5000, "summary.targetp2"
    ),
    "targetp-long-delta": ToolSpec(
        "targetp-long-delta", "targetp20-linux-x86_64-native", 5000,
        "summary.targetp2",
    ),
    "signalp-fast": ToolSpec(
        "signalp-fast", "signalp60i-default-cuda126-overlay", 1000,
        "prediction_results.txt",
    ),
}

NORMALIZED_FIELDS = (
    "gene_id", "tool_id", "selected_version", "run_scope", "run_mode",
    "organism_mode", "prediction_label", "probabilities_json", "sorting_signal",
    "membrane_type", "cleavage_site", "input_truncated", "input_length", "input_segments",
    "batch_id", "raw_output_id", "raw_output_sha256",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_set_digest(paths: Sequence[Path], base: Path) -> str:
    digest = hashlib.sha256()
    for path in sorted(paths, key=lambda item: str(item.relative_to(base))):
        relative = str(path.relative_to(base))
        digest.update(relative.encode())
        digest.update(b"\0")
        digest.update(sha256(path).encode())
        digest.update(b"\0")
        digest.update(str(path.stat().st_size).encode())
        digest.update(b"\n")
    return digest.hexdigest()


def _wrap(sequence: str, width: int = 60) -> str:
    return "\n".join(sequence[index:index + width] for index in range(0, len(sequence), width))


def _read_topology(path: Path) -> dict[str, Mapping[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != PROTEIN_COUNT:
        raise ValueError(f"Expected {PROTEIN_COUNT} topology rows, observed {len(rows)}")
    by_id = {row["gene_id"]: row for row in rows}
    if len(by_id) != len(rows):
        raise ValueError("Frozen topology contains duplicate gene IDs")
    return by_id


def validate_frozen_records(root: Path) -> list[dict[str, str]]:
    records = read_fasta(root / INPUT_FASTA)
    topology = _read_topology(root / TOPOLOGY)
    if len(records) != PROTEIN_COUNT:
        raise ValueError(f"Expected {PROTEIN_COUNT} FASTA records, observed {len(records)}")
    observed_ids = {record["gene_id"] for record in records}
    if observed_ids != set(topology):
        raise ValueError("Frozen FASTA and topology gene IDs differ")
    for record in records:
        expected = topology[record["gene_id"]]
        observed_hash = hashlib.sha256(record["sequence"].encode()).hexdigest()
        if observed_hash != expected["sequence_sha256"]:
            raise ValueError(f"Sequence SHA-256 mismatch for {record['gene_id']}")
        if len(record["sequence"]) != int(expected["protein_length"]):
            raise ValueError(f"Protein length mismatch for {record['gene_id']}")
    return records


def forced_review_records(
    root: Path, records: Sequence[Mapping[str, str]]
) -> list[Mapping[str, str]]:
    queue = root / "reports/hx308-v02-localization/localization_review_queue.tsv"
    with queue.open(encoding="utf-8", newline="") as handle:
        review_ids = {
            row["gene_id"] for row in csv.DictReader(handle, delimiter="\t")
        }
    by_id = {record["gene_id"]: record for record in records}
    missing = sorted(review_ids - set(by_id))
    if missing:
        raise ValueError(f"Forced-review IDs absent from frozen proteome: {missing[:10]}")
    return [record for record in records if record["gene_id"] in review_ids]


def delta_review_records(
    root: Path,
    records: Sequence[Mapping[str, str]],
    normalized_name: str,
) -> list[Mapping[str, str]]:
    selected = forced_review_records(root, records)
    normalized = (
        root / "reports/hx308-v02-localization/source-results" / normalized_name
    )
    completed: set[str] = set()
    if normalized.is_file():
        with normalized.open(encoding="utf-8", newline="") as handle:
            completed = {
                row["gene_id"] for row in csv.DictReader(handle, delimiter="\t")
            }
    delta = [record for record in selected if record["gene_id"] not in completed]
    if not delta:
        raise ValueError(f"No missing forced-review records remain for {normalized_name}")
    return delta


def resolve_runtime(root: Path, value: Path | None = None) -> Path:
    if value is None:
        configured = os.environ.get(RUNTIME_ENV)
        if not configured:
            raise ValueError(f"Set {RUNTIME_ENV} to the external licensed runtime root")
        value = Path(configured)
    runtime = value.expanduser().resolve()
    repository = root.resolve()
    if runtime == repository or repository in runtime.parents or runtime in repository.parents:
        raise ValueError("Licensed runtime must be outside the repository tree")
    if not runtime.is_dir():
        raise FileNotFoundError(runtime)
    return runtime


def prepare_batches(
    root: Path,
    runtime: Path,
    tool: str,
    records: Sequence[Mapping[str, str]] | None = None,
) -> dict[str, object]:
    if tool not in TOOL_SPECS:
        raise ValueError(f"Unsupported tool: {tool}")
    records = list(records if records is not None else validate_frozen_records(root))
    if tool in {"deeploc-accurate", "targetp-long"}:
        records = list(forced_review_records(root, records))
    elif tool == "deeploc-accurate-delta":
        records = list(delta_review_records(root, records, "deeploc-accurate.tsv"))
    elif tool == "targetp-long-delta":
        records = list(delta_review_records(root, records, "targetp-long.tsv"))
    spec = TOOL_SPECS[tool]
    input_dir = runtime / "inputs" / tool
    input_dir.mkdir(parents=True, exist_ok=True)
    os.chmod(input_dir, 0o700)
    batches: list[dict[str, object]] = []
    for offset in range(0, len(records), spec.batch_limit):
        batch = records[offset:offset + spec.batch_limit]
        batch_id = f"{len(batches) + 1:03d}"
        path = input_dir / f"hx308_{tool}_batch_{batch_id}.fasta"
        with path.open("w", encoding="utf-8") as handle:
            for record in batch:
                handle.write(f">{record['gene_id']}\n{_wrap(record['sequence'])}\n")
        os.chmod(path, 0o600)
        batches.append({
            "batch_id": batch_id,
            "path": str(path),
            "protein_count": len(batch),
            "first_gene_id": batch[0]["gene_id"],
            "last_gene_id": batch[-1]["gene_id"],
            "sha256": sha256(path),
        })
    manifest = {
        "schema_version": "ihx308-v02-licensed-tool-batches-1",
        "tool_id": tool,
        "environment_id": spec.environment_id,
        "batch_limit": spec.batch_limit,
        "protein_count": len(records),
        "input_fasta": str(root / INPUT_FASTA),
        "input_fasta_sha256": sha256(root / INPUT_FASTA),
        "batches": batches,
    }
    manifest_path = input_dir / "batch_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.chmod(manifest_path, 0o600)
    return manifest


def _deeploc_command(runtime: Path, fasta: Path, output: Path, mode: str) -> tuple[list[str], dict[str, str]]:
    package = runtime / "deeploc" / "deeploc2_package"
    python = runtime / "envs" / "deeploc" / "bin" / "python"
    script = "from DeepLoc2.deeploc2 import predict; predict()"
    environment = {
        "PYTHONPATH": str(package),
        "TORCH_HOME": str(runtime / "cache" / "torch"),
        # PyTorch >=2.6 changed torch.load's default. DeepLoc/fair-esm 2.0
        # predates that change and loads a trusted public ESM checkpoint.
        "TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD": "1",
        "HF_HOME": str(runtime / "cache" / "huggingface"),
        "TRANSFORMERS_CACHE": str(runtime / "cache" / "huggingface" / "hub"),
    }
    if mode == "Accurate":
        local_model = runtime / "cache" / "huggingface" / "prot_t5_xl_half_uniref50-enc"
        if not (local_model / "pytorch_model.bin").is_file():
            raise FileNotFoundError(
                "DeepLoc Accurate requires the existing external ProtT5 cache at "
                f"{local_model}"
            )
        environment["DEEPLOC_PROTT5_DIR"] = str(local_model)
        # DeepLoc 2.1 hard-codes the full-precision Hugging Face identifier.
        # Redirect both loaders to the already frozen encoder-only fp16 revision,
        # which has equivalent encoder outputs and fits the available default GPU.
        script = ";".join([
            "import os,torch,transformers",
            "p=os.environ['DEEPLOC_PROTT5_DIR']",
            "om=transformers.T5EncoderModel.from_pretrained",
            "ot=transformers.T5Tokenizer.from_pretrained",
            "transformers.T5EncoderModel.from_pretrained=classmethod(lambda cls,*a,**k: om(p,torch_dtype=torch.float16,local_files_only=True))",
            "transformers.T5Tokenizer.from_pretrained=classmethod(lambda cls,*a,**k: ot(p,do_lower_case=False,local_files_only=True))",
            "from DeepLoc2.deeploc2 import predict",
            "predict()",
        ])
    return [
        str(python), "-c", script, "--fasta", str(fasta), "--output", str(output),
        "--model", mode, "--device", "cuda",
    ], environment


def _signalp_command(runtime: Path, fasta: Path, output: Path) -> tuple[list[str], dict[str, str]]:
    package = runtime / "signalp" / "signalp6_fast" / "signalp-6-package"
    python = runtime / "envs" / "signalp" / "bin" / "python"
    gpu_models = runtime / "cache" / "signalp-gpu-fast"
    cpu_models = package / "models"
    model_dir = gpu_models if (gpu_models / "distilled_model_signalp6.pt").is_file() else cpu_models
    return [
        str(python), "-c", "from signalp import predict; predict()",
        "--fastafile", str(fasta),
        "--organism", "eukarya", "--output_dir", str(output), "--format", "none",
        "--mode", "fast", "--model_dir", str(model_dir), "--bsize", "20",
        "--torch_num_threads", "8", "--write_procs", "1",
    ], {"PYTHONPATH": str(package)}


def _targetp_command(
    runtime: Path, fasta: Path, output: Path, *, long_output: bool = False
) -> tuple[list[str], dict[str, str]]:
    binary = runtime / "targetp" / "targetp-2.0" / "bin" / "targetp"
    return [
        str(binary), "-fasta", str(fasta), "-org", "non-pl", "-format",
        "long" if long_output else "short", "-plot", "none",
        "-batch", "100", "-prefix", str(output / "hx308_targetp"),
        "-tmp", str(output / "tmp"), "-verbose=false",
    ], {}


def _expected_output(tool: str, output: Path) -> Path | None:
    if tool.startswith("deeploc"):
        matches = sorted(output.glob("results_*.csv"))
        return matches[0] if len(matches) == 1 else None
    if tool in {"targetp", "targetp-long"}:
        matches = sorted(output.glob("hx308_targetp*_summary.targetp2"))
        return matches[0] if len(matches) == 1 else None
    if tool == "signalp-fast":
        path = output / "prediction_results.txt"
        return path if path.is_file() else None
    return None


def _prediction_count(tool: str, path: Path) -> int:
    if tool.startswith("deeploc"):
        with path.open(encoding="utf-8") as handle:
            return max(0, sum(1 for _ in handle) - 1)
    with path.open(encoding="utf-8") as handle:
        return sum(1 for line in handle if line.strip() and not line.startswith("#"))


def _run_batch(
    runtime: Path,
    tool: str,
    batch: Mapping[str, object],
    gpu: str,
    *,
    resume: bool,
) -> dict[str, object]:
    base_tool = tool.removesuffix("-delta")
    batch_id = str(batch["batch_id"])
    fasta = Path(str(batch["path"]))
    output = runtime / "outputs" / tool / f"batch-{batch_id}"
    output.mkdir(parents=True, exist_ok=True)
    os.chmod(output, 0o700)
    expected_count = int(batch["protein_count"])
    existing = _expected_output(base_tool, output)
    if resume and existing and _prediction_count(base_tool, existing) == expected_count:
        return {
            "batch_id": batch_id, "status": "reused_verified", "output": str(existing),
            "output_sha256": sha256(existing), "protein_count": expected_count,
        }
    if any(output.iterdir()):
        stale = output.with_name(f"{output.name}-incomplete-{int(time.time())}")
        output.rename(stale)
        output.mkdir(mode=0o700)
    if base_tool == "deeploc-fast":
        command, extra_env = _deeploc_command(runtime, fasta, output, "Fast")
    elif base_tool == "deeploc-accurate":
        command, extra_env = _deeploc_command(runtime, fasta, output, "Accurate")
    elif base_tool in {"targetp", "targetp-long"}:
        (output / "tmp").mkdir()
        command, extra_env = _targetp_command(
            runtime, fasta, output, long_output=base_tool == "targetp-long"
        )
    elif base_tool == "signalp-fast":
        command, extra_env = _signalp_command(runtime, fasta, output)
    else:
        raise ValueError(tool)
    environment = os.environ.copy()
    environment.update(extra_env)
    if base_tool not in {"targetp", "targetp-long"}:
        environment["CUDA_VISIBLE_DEVICES"] = gpu
    started = time.time()
    completed = subprocess.run(
        command, cwd=output, env=environment, text=True, capture_output=True, check=False
    )
    (output / "stdout.txt").write_text(completed.stdout, encoding="utf-8")
    (output / "stderr.txt").write_text(completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(
            f"{tool} batch {batch_id} failed with exit {completed.returncode}; "
            f"see {output / 'stderr.txt'}"
        )
    result = _expected_output(base_tool, output)
    if result is None or _prediction_count(base_tool, result) != expected_count:
        raise RuntimeError(f"{tool} batch {batch_id} output coverage mismatch")
    record = {
        "batch_id": batch_id, "status": "completed", "output": str(result),
        "output_sha256": sha256(result), "protein_count": expected_count,
        "elapsed_seconds": round(time.time() - started, 3), "gpu": gpu,
        "command": command,
    }
    (output / "run_record.json").write_text(
        json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return record


def run_tool(
    root: Path,
    runtime: Path,
    tool: str,
    *,
    jobs: int = 1,
    gpus: Sequence[str] = ("0",),
    resume: bool = True,
) -> list[dict[str, object]]:
    if jobs < 1:
        raise ValueError("jobs must be positive")
    if not gpus:
        raise ValueError("At least one GPU identifier is required")
    manifest_path = runtime / "inputs" / tool / "batch_manifest.json"
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    else:
        manifest = prepare_batches(root, runtime, tool)
    batches = list(manifest["batches"])
    results: list[dict[str, object]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = {
            executor.submit(
                _run_batch, runtime, tool, batch, gpus[index % len(gpus)], resume=resume
            ): str(batch["batch_id"])
            for index, batch in enumerate(batches)
        }
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
    results.sort(key=lambda row: str(row["batch_id"]))
    summary_path = runtime / "outputs" / tool / "run_summary.json"
    summary_path.write_text(
        json.dumps({"tool_id": tool, "batches": results}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return results


def environment_health(runtime: Path) -> dict[str, object]:
    required = {
        "deeploc_python": runtime / "envs/deeploc/bin/python",
        "deeploc_package": runtime / "deeploc/deeploc2_package/DeepLoc2/deeploc2.py",
        "targetp_binary": runtime / "targetp/targetp-2.0/bin/targetp",
        "signalp_python": runtime / "envs/signalp/bin/python",
        "signalp_package": runtime / "signalp/signalp6_fast/signalp-6-package/signalp/__init__.py",
        "signalp_fast_model": runtime / "signalp/signalp6_fast/signalp-6-package/models/distilled_model_signalp6.pt",
    }
    missing = [name for name, path in required.items() if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Licensed runtime lacks: {', '.join(missing)}")
    return {
        "status": "PASS", "runtime": str(runtime),
        "environment_ids": sorted({spec.environment_id for spec in TOOL_SPECS.values()}),
        "required_files": {name: str(path) for name, path in required.items()},
    }


def _clean_probability(value: str) -> float:
    number = float(value)
    if not 0.0 <= number <= 1.0:
        raise ValueError(f"Probability outside [0, 1]: {value}")
    return number


def _cleavage_site(text: str) -> str:
    if not text:
        return ""
    import re

    match = re.search(r"CS pos:\s*(\d+-\d+)", text)
    return match.group(1) if match else ""


def _discover_outputs(runtime: Path, tool: str) -> list[tuple[str, Path]]:
    roots: list[Path]
    if tool in {"targetp", "targetp-long"}:
        roots = (
            [runtime / "outputs/targetp", runtime / "outputs/targetp-full"]
            if tool == "targetp" else [
                runtime / "outputs/targetp-long",
                runtime / "outputs/targetp-long-delta",
            ]
        )
        pattern = "*_summary.targetp2"
    elif tool == "signalp-fast":
        roots = [runtime / "outputs/signalp-fast"]
        pattern = "prediction_results.txt"
    elif tool in {"deeploc-fast", "deeploc-accurate"}:
        roots = [runtime / f"outputs/{tool}"]
        if tool == "deeploc-accurate":
            roots.append(runtime / "outputs/deeploc-accurate-delta")
        pattern = "results_*.csv"
    else:
        raise ValueError(tool)
    candidates: list[tuple[str, Path]] = []
    for base in roots:
        if not base.is_dir():
            continue
        for path in sorted(base.glob(f"batch-*/*{pattern}" if pattern.startswith("_") else f"batch-*/{pattern}")):
            batch_id = path.parent.name.removeprefix("batch-")
            candidates.append((batch_id, path))
    if not candidates:
        raise FileNotFoundError(f"No completed {tool} outputs found under the licensed runtime")
    return candidates


def _normalize_targetp(
    path: Path,
    batch_id: str,
    raw_id: str,
    raw_sha: str,
    *,
    long_output: bool = False,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8", newline="") as handle:
        data = [line for line in handle if line.strip() and not line.startswith("#")]
    reader = csv.reader(data, delimiter="\t")
    for values in reader:
        if len(values) < 6:
            raise ValueError(f"Malformed TargetP row in {path}: {values}")
        gene_id, label, other, sp, mtp, cleavage = values[:6]
        probabilities = {
            "noTP": _clean_probability(other),
            "SP": _clean_probability(sp),
            "mTP": _clean_probability(mtp),
        }
        rows.append({
            "gene_id": gene_id, "tool_id": "targetp", "selected_version": "2.0",
            "run_scope": "forced_review" if long_output else "full_baseline",
            "run_mode": "Long output" if long_output else "Short output",
            "organism_mode": "Non-plant", "prediction_label": label,
            "probabilities_json": json.dumps(probabilities, separators=(",", ":"), sort_keys=True),
            "sorting_signal": label if label != "noTP" else "",
            "membrane_type": "",
            "cleavage_site": _cleavage_site(cleavage), "input_truncated": "false",
            "input_length": "", "input_segments": "", "batch_id": batch_id,
            "raw_output_id": raw_id, "raw_output_sha256": raw_sha,
        })
    return rows


def _normalize_signalp(path: Path, batch_id: str, raw_id: str, raw_sha: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8", newline="") as handle:
        data = [line for line in handle if line.strip() and not line.startswith("#")]
    reader = csv.reader(data, delimiter="\t")
    for values in reader:
        if len(values) < 5:
            raise ValueError(f"Malformed SignalP row in {path}: {values}")
        gene_id, label, other, sp, cleavage = values[:5]
        probabilities = {
            "OTHER": _clean_probability(other),
            "SP(Sec/SPI)": _clean_probability(sp),
        }
        rows.append({
            "gene_id": gene_id, "tool_id": "signalp", "selected_version": "6.0i_fast",
            "run_scope": "full_baseline", "run_mode": "Fast;Short output",
            "organism_mode": "Eukarya", "prediction_label": label,
            "probabilities_json": json.dumps(probabilities, separators=(",", ":"), sort_keys=True),
            "sorting_signal": "Signal peptide" if label == "SP" else "",
            "membrane_type": "",
            "cleavage_site": _cleavage_site(cleavage), "input_truncated": "false",
            "input_length": "", "input_segments": "", "batch_id": batch_id,
            "raw_output_id": raw_id, "raw_output_sha256": raw_sha,
        })
    return rows


def _normalize_deeploc(
    path: Path,
    batch_id: str,
    raw_id: str,
    raw_sha: str,
    topology: Mapping[str, Mapping[str, str]],
    *,
    accurate: bool,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {
            "Protein_ID", "Localizations", "Signals", "Membrane types", "Cytoplasm", "Nucleus",
            "Extracellular", "Cell membrane", "Mitochondrion", "Plastid",
            "Endoplasmic reticulum", "Lysosome/Vacuole", "Golgi apparatus",
            "Peroxisome", "Peripheral", "Transmembrane", "Lipid anchor", "Soluble",
        }
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"DeepLoc output schema mismatch: {path}")
        probability_fields = [
            "Cytoplasm", "Nucleus", "Extracellular", "Cell membrane", "Mitochondrion", "Plastid",
            "Endoplasmic reticulum", "Lysosome/Vacuole", "Golgi apparatus",
            "Peroxisome", "Peripheral", "Transmembrane", "Lipid anchor", "Soluble",
        ]
        for source in reader:
            gene_id = source["Protein_ID"]
            if gene_id not in topology:
                raise ValueError(f"DeepLoc output gene absent from frozen topology: {gene_id}")
            length = int(topology[gene_id]["protein_length"])
            limit = 4000 if accurate else 1022
            half = limit // 2
            truncated = length > limit
            segments = ""
            if truncated:
                segments = f"1-{half};{length - half + 1}-{length}"
            probabilities = {
                field: _clean_probability(source[field]) for field in probability_fields
            }
            rows.append({
                "gene_id": gene_id, "tool_id": "deeploc", "selected_version": "2.1",
                "run_scope": "forced_review" if accurate else "full_baseline",
                "run_mode": "Accurate;Short output" if accurate else "Fast;Short output",
                "organism_mode": "Eukaryote", "prediction_label": source["Localizations"],
                "probabilities_json": json.dumps(probabilities, separators=(",", ":"), sort_keys=True),
                "sorting_signal": source["Signals"],
                "membrane_type": source["Membrane types"], "cleavage_site": "",
                "input_truncated": str(truncated).lower(),
                "input_length": str(min(length, limit)), "input_segments": segments,
                "batch_id": batch_id, "raw_output_id": raw_id,
                "raw_output_sha256": raw_sha,
            })
    return rows


def normalize_results(
    root: Path,
    runtime: Path,
    tool: str,
    destination: Path,
) -> dict[str, object]:
    topology = _read_topology(root / TOPOLOGY)
    rows: list[dict[str, str]] = []
    raw_outputs: list[dict[str, object]] = []
    for batch_id, path in _discover_outputs(runtime, tool):
        raw_sha = sha256(path)
        raw_id = f"licensed-runtime:{path.relative_to(runtime)}"
        if tool in {"targetp", "targetp-long"}:
            parsed = _normalize_targetp(
                path, batch_id, raw_id, raw_sha,
                long_output=tool == "targetp-long",
            )
        elif tool == "signalp-fast":
            parsed = _normalize_signalp(path, batch_id, raw_id, raw_sha)
        else:
            parsed = _normalize_deeploc(
                path, batch_id, raw_id, raw_sha, topology,
                accurate=tool == "deeploc-accurate",
            )
        rows.extend(parsed)
        raw_record: dict[str, object] = {
            "batch_id": batch_id, "raw_output_id": raw_id, "sha256": raw_sha,
            "bytes": path.stat().st_size, "rows": len(parsed),
        }
        if tool == "signalp-fast":
            auxiliary = []
            for name in (
                "output.json", "output.gff3", "region_output.gff3",
                "processed_entries.fasta",
            ):
                artifact = path.parent / name
                if not artifact.is_file():
                    raise FileNotFoundError(artifact)
                auxiliary.append({
                    "raw_output_id": f"licensed-runtime:{artifact.relative_to(runtime)}",
                    "sha256": sha256(artifact), "bytes": artifact.stat().st_size,
                })
            raw_record["auxiliary_outputs"] = auxiliary
        if tool == "targetp-long":
            long_files = sorted(path.parent.glob("hx308_targetp_*_pred.txt"))
            if len(long_files) != len(parsed):
                raise ValueError(
                    f"TargetP Long file coverage mismatch in {path.parent}"
                )
            raw_record["long_output_files"] = len(long_files)
            raw_record["long_output_bytes"] = sum(
                item.stat().st_size for item in long_files
            )
            raw_record["long_output_tree_sha256"] = _file_set_digest(
                long_files, path.parent
            )
        raw_outputs.append(raw_record)
    ids = [row["gene_id"] for row in rows]
    if len(ids) != len(set(ids)):
        raise ValueError(f"Duplicate {tool} predictions across raw outputs")
    expected = set(topology)
    if tool not in {"deeploc-accurate", "targetp-long"} and set(ids) != expected:
        missing = sorted(expected - set(ids))
        extra = sorted(set(ids) - expected)
        raise ValueError(f"{tool} coverage mismatch; missing={missing[:10]}, extra={extra[:10]}")
    rows.sort(key=lambda row: row["gene_id"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=NORMALIZED_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    manifest = {
        "schema_version": "ihx308-v02-normalized-localization-source-1",
        "tool_id": tool, "environment_id": TOOL_SPECS[tool].environment_id,
        "protein_rows": len(rows), "normalized_sha256": sha256(destination),
        "normalized_bytes": destination.stat().st_size,
        "raw_outputs": raw_outputs,
    }
    manifest_path = destination.with_suffix(".manifest.json")
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest
