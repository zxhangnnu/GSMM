"""Reproducible MEMOTE runner and scorecard writer."""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.metadata
import json
import subprocess
from pathlib import Path
from typing import Any

from gsmm.qa.sbml import sha256_file


SCORECARD_FIELDS = ("scope", "identifier", "parameter", "result", "metric", "score", "title")


def _json_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, (str, int, float, bool)):
        return str(value)
    return json.dumps(value, ensure_ascii=False, sort_keys=True)


def _numeric_score(metric: Any) -> str:
    if isinstance(metric, (int, float)) and not isinstance(metric, bool):
        return f"{1.0 - float(metric):.12g}"
    return ""


def build_memote_scorecard(payload: dict[str, object]) -> tuple[list[dict[str, str]], dict[str, object]]:
    """Compute MEMOTE's official score and flatten tests into an auditable TSV."""
    from memote.suite.reporting import ReportConfiguration, SnapshotReport
    from memote.suite.results import MemoteResult

    report = SnapshotReport(
        result=MemoteResult(payload),
        configuration=ReportConfiguration.load(),
    )
    enriched = dict(report.result)
    rows = [{
        "scope": "overall",
        "identifier": "memote_total_score",
        "parameter": "",
        "result": "informational_not_sole_gate",
        "metric": f"{float(enriched['score']['total_score']):.12g}",
        "score": f"{float(enriched['score']['total_score']):.12g}",
        "title": "MEMOTE total score",
    }]
    for section in enriched["score"]["sections"]:
        rows.append({
            "scope": "section",
            "identifier": str(section["section"]),
            "parameter": "",
            "result": "informational_not_sole_gate",
            "metric": f"{float(section['score']):.12g}",
            "score": f"{float(section['score']):.12g}",
            "title": "MEMOTE section score",
        })
    for test_id, test in sorted(payload.get("tests", {}).items()):
        result = test.get("result", "")
        metric = test.get("metric")
        title = str(test.get("title", ""))
        if isinstance(result, dict):
            keys = sorted(set(result) | (set(metric) if isinstance(metric, dict) else set()))
            for parameter in keys:
                parameter_metric = metric.get(parameter) if isinstance(metric, dict) else metric
                rows.append({
                    "scope": "test",
                    "identifier": test_id,
                    "parameter": str(parameter),
                    "result": str(result.get(parameter, "")),
                    "metric": _json_value(parameter_metric),
                    "score": _numeric_score(parameter_metric),
                    "title": title,
                })
        else:
            rows.append({
                "scope": "test",
                "identifier": test_id,
                "parameter": "",
                "result": str(result),
                "metric": _json_value(metric),
                "score": _numeric_score(metric),
                "title": title,
            })
    return rows, enriched


def _write_scorecard(rows: list[dict[str, str]], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SCORECARD_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _hash_if_present(path: Path) -> str:
    return sha256_file(path) if path.exists() else ""


def run_memote_snapshot(
    model_path: Path,
    output_directory: Path,
    *,
    memote_executable: Path,
    solver: str = "glpk",
    solver_timeout: int = 10,
    baseline_only: bool = False,
) -> dict[str, object]:
    """Run MEMOTE once, then derive HTML and a TSV scorecard from the same JSON."""
    model_path = model_path.resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    raw_json = output_directory / "memote.json.gz"
    scored_json = output_directory / "memote.scored.json.gz"
    html = output_directory / "memote.html"
    scorecard = output_directory / "memote_scorecard.tsv"
    stdout_path = output_directory / "memote_stdout.txt"
    stderr_path = output_directory / "memote_stderr.txt"
    metadata_path = output_directory / "run_metadata.json"
    for path in (raw_json, scored_json, html, scorecard, stdout_path, stderr_path, metadata_path):
        path.unlink(missing_ok=True)  # Never reuse stale evidence after a failed MEMOTE invocation.
    command = [
        str(memote_executable.resolve()), "run", "--ignore-git",
        "--filename", str(raw_json.resolve()),
        "--solver", solver,
        "--solver-timeout", str(solver_timeout),
        str(model_path),
    ]
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    stdout_path.write_text(completed.stdout, encoding="utf-8")
    stderr_path.write_text(completed.stderr, encoding="utf-8")
    if not raw_json.exists():
        raise RuntimeError(f"MEMOTE produced no JSON (exit {completed.returncode}); see {stderr_path}")
    with gzip.open(raw_json, "rt", encoding="utf-8") as handle:
        payload = json.load(handle)
    rows, enriched = build_memote_scorecard(payload)
    _write_scorecard(rows, scorecard)
    from memote.suite.reporting import ReportConfiguration, SnapshotReport
    from memote.suite.results import MemoteResult
    report = SnapshotReport(
        result=MemoteResult(payload),
        configuration=ReportConfiguration.load(),
    )
    html.write_text(report.render_html(), encoding="utf-8")
    with gzip.open(scored_json, "wt", encoding="utf-8") as handle:
        json.dump(enriched, handle, ensure_ascii=False, sort_keys=True)
    package_versions = payload.get("meta", {}).get("packages", {})
    metadata = {
        "model_path": model_path.as_posix(),
        "model_sha256": sha256_file(model_path),
        "baseline_only": baseline_only,
        "acceptance_scope": "reference_baseline_only" if baseline_only else "candidate_model_qa",
        "command_argv": command,
        "exit_code": completed.returncode,
        "versions": {
            "memote": importlib.metadata.version("memote"),
            "cobra": package_versions.get("cobra", ""),
            "python": payload.get("meta", {}).get("python", ""),
        },
        "memote_total_score": enriched["score"]["total_score"],
        "gate_interpretation": "informational; never sufficient without SBML, chemistry, energy, GPR and metabolic-task gates",
        "artifacts": {
            path.name: _hash_if_present(path)
            for path in (raw_json, scored_json, html, scorecard, stdout_path, stderr_path)
        },
    }
    metadata_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return metadata
