"""Map WT 48 h transcript abundance to model genes and GPRs as soft evidence."""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import math
import statistics
from pathlib import Path
from typing import Any, Mapping, Sequence

from cobra.io import read_sbml_model


GENE_FIELDS = (
    "gene_id", "sample_1_tpm", "sample_2_tpm", "mean_tpm", "minimum_tpm",
    "maximum_tpm", "parallel_sample_cv", "model_reaction_count",
    "detected_both_tpm_ge_0_1", "detected_both_tpm_ge_1", "evidence_role",
)
REACTION_FIELDS = (
    "reaction_id", "reaction_name", "gpr", "gpr_gene_count",
    "all_gpr_genes_quantified", "sample_1_gpr_tpm_proxy",
    "sample_2_gpr_tpm_proxy", "mean_gpr_tpm_proxy",
    "supported_both_tpm_ge_0_1", "supported_both_tpm_ge_1",
    "interpretation",
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_tpm_matrix(path: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if len(fields) != 3 or fields[0] != "gene_id":
            raise ValueError("Expected gene_id plus exactly two RNA sample columns")
        samples = fields[1:]
        rows: dict[str, dict[str, float]] = {}
        for row in reader:
            gene = row["gene_id"]
            if not gene or gene in rows:
                raise ValueError(f"Empty or duplicate gene ID in TPM matrix: {gene}")
            values = {sample: float(row[sample]) for sample in samples}
            if any(not math.isfinite(value) or value < 0 for value in values.values()):
                raise ValueError(f"Invalid TPM for {gene}")
            rows[gene] = values
    return samples, rows


def _numeric_gpr(node: ast.AST | None, values: Mapping[str, float]) -> float | None:
    if node is None:
        return None
    if isinstance(node, ast.Name):
        return values[node.id]
    if isinstance(node, ast.BoolOp):
        children = [_numeric_gpr(child, values) for child in node.values]
        if any(value is None for value in children):
            raise ValueError("Nested empty GPR node")
        numeric = [float(value) for value in children if value is not None]
        if isinstance(node.op, ast.And):
            return min(numeric)
        if isinstance(node.op, ast.Or):
            return max(numeric)
    raise ValueError(f"Unsupported GPR AST node: {ast.dump(node)}")


def _write_tsv(path: Path, fields: Sequence[str], rows: Sequence[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def _write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def build_expression_evidence(
    *,
    repo_root: Path,
    model_path: Path,
    tpm_path: Path,
    rna_qc_path: Path,
    output_dir: Path,
    report_dir: Path,
) -> dict[str, Any]:
    samples, tpm = _read_tpm_matrix(tpm_path)
    rna_qc = json.loads(rna_qc_path.read_text(encoding="utf-8"))
    model = read_sbml_model(str(model_path))
    model_genes = {gene.id for gene in model.genes}
    quantified = set(tpm)
    missing_model_genes = sorted(model_genes - quantified)
    if missing_model_genes:
        raise ValueError(f"Model genes absent from quantification: {missing_model_genes[:10]}")

    gene_rows: list[dict[str, Any]] = []
    for gene in sorted(model.genes, key=lambda item: item.id):
        values = [tpm[gene.id][sample] for sample in samples]
        mean = statistics.fmean(values)
        cv = statistics.pstdev(values) / mean if mean > 0 else 0.0
        gene_rows.append({
            "gene_id": gene.id,
            "sample_1_tpm": f"{values[0]:.12g}",
            "sample_2_tpm": f"{values[1]:.12g}",
            "mean_tpm": f"{mean:.12g}",
            "minimum_tpm": f"{min(values):.12g}",
            "maximum_tpm": f"{max(values):.12g}",
            "parallel_sample_cv": f"{cv:.12g}",
            "model_reaction_count": str(len(gene.reactions)),
            "detected_both_tpm_ge_0_1": str(min(values) >= 0.1).lower(),
            "detected_both_tpm_ge_1": str(min(values) >= 1.0).lower(),
            "evidence_role": "condition_expression_support_not_enzyme_activity_or_flux",
        })

    reaction_rows: list[dict[str, Any]] = []
    for reaction in sorted(model.reactions, key=lambda item: item.id):
        genes = sorted(gene.id for gene in reaction.genes)
        all_quantified = set(genes) <= quantified
        scores: list[float] = []
        if genes and all_quantified:
            for sample in samples:
                score = _numeric_gpr(
                    reaction.gpr.body,
                    {gene: tpm[gene][sample] for gene in genes},
                )
                assert score is not None
                scores.append(score)
        reaction_rows.append({
            "reaction_id": reaction.id,
            "reaction_name": reaction.name,
            "gpr": reaction.gene_reaction_rule,
            "gpr_gene_count": str(len(genes)),
            "all_gpr_genes_quantified": str(all_quantified).lower() if genes else "not_applicable_no_gpr",
            "sample_1_gpr_tpm_proxy": f"{scores[0]:.12g}" if scores else "",
            "sample_2_gpr_tpm_proxy": f"{scores[1]:.12g}" if scores else "",
            "mean_gpr_tpm_proxy": f"{statistics.fmean(scores):.12g}" if scores else "",
            "supported_both_tpm_ge_0_1": str(bool(scores) and min(scores) >= 0.1).lower(),
            "supported_both_tpm_ge_1": str(bool(scores) and min(scores) >= 1.0).lower(),
            "interpretation": (
                "AND=min and OR=max transcript proxy; soft condition evidence only; "
                "not enzyme abundance, reaction activity, direction, flux, or a bound"
            ),
        })

    output_dir.mkdir(parents=True, exist_ok=True)
    gene_path = output_dir / "model_gene_expression_evidence.tsv"
    reaction_path = output_dir / "model_reaction_expression_evidence.tsv"
    _write_tsv(gene_path, GENE_FIELDS, gene_rows)
    _write_tsv(reaction_path, REACTION_FIELDS, reaction_rows)

    gpr_rows = [row for row in reaction_rows if int(row["gpr_gene_count"]) > 0]
    pufa_genes = ("A1117", "A1592", "A1593", "A4585")
    pufa_support = {
        gene: {
            "quantified": gene in quantified,
            "detected_both_tpm_ge_0_1": min(tpm[gene][sample] for sample in samples) >= 0.1,
            "detected_both_tpm_ge_1": min(tpm[gene][sample] for sample in samples) >= 1.0,
        }
        for gene in pufa_genes
    }
    summary = {
        "schema_version": "hx308-v0.3-expression-evidence-1",
        "status": (
            "PASS"
            if not missing_model_genes
            and str(rna_qc["status"]).startswith("PASS")
            and all(row["all_gpr_genes_quantified"] == "true" for row in gpr_rows)
            else "REVIEW_REQUIRED"
        ),
        "condition": "wild_type_48h",
        "sample_ids": samples,
        "replicate_interpretation": rna_qc["replicate_interpretation"],
        "differential_expression_status": "not_applicable_single_condition_no_control",
        "model_path": model_path.relative_to(repo_root).as_posix(),
        "model_gene_count": len(model_genes),
        "quantified_reference_gene_count": len(quantified),
        "model_genes_quantified": len(model_genes) - len(missing_model_genes),
        "model_gene_mapping_fraction": (len(model_genes) - len(missing_model_genes)) / len(model_genes),
        "model_gene_detection": {
            "both_samples_tpm_ge_0_1": sum(row["detected_both_tpm_ge_0_1"] == "true" for row in gene_rows),
            "both_samples_tpm_ge_1": sum(row["detected_both_tpm_ge_1"] == "true" for row in gene_rows),
        },
        "model_reactions": {
            "total": len(reaction_rows),
            "with_gpr": len(gpr_rows),
            "all_gpr_genes_quantified": sum(row["all_gpr_genes_quantified"] == "true" for row in gpr_rows),
            "supported_both_tpm_ge_0_1": sum(row["supported_both_tpm_ge_0_1"] == "true" for row in gpr_rows),
            "supported_both_tpm_ge_1": sum(row["supported_both_tpm_ge_1"] == "true" for row in gpr_rows),
        },
        "pufa_system_gene_support": pufa_support,
        "integration_policy": {
            "gpr_proxy": "AND=min, OR=max",
            "model_change": "none; evidence tables are linked without changing topology, GPRs, or bounds",
            "low_expression_policy": "never delete or close a reaction from one condition and two untyped parallel samples",
            "interpretation": "transcript abundance is soft support, not enzyme activity or flux",
        },
        "restricted_outputs": {
            "gene_evidence": gene_path.relative_to(repo_root).as_posix(),
            "gene_evidence_sha256": _sha256(gene_path),
            "reaction_evidence": reaction_path.relative_to(repo_root).as_posix(),
            "reaction_evidence_sha256": _sha256(reaction_path),
            "redistribution_status": "restricted_project_derived_data_not_committed",
        },
        "inputs": {
            "tpm_matrix_sha256": _sha256(tpm_path),
            "rna_qc_summary_sha256": _sha256(rna_qc_path),
            "model_sha256": _sha256(model_path),
        },
    }
    _write_json(report_dir / "summary.json", summary)
    readme = f"""# HX-308 v0.3 expression evidence

WT 48 h TPM values were mapped to all {len(model_genes):,} simulation-ready
model genes. GPR transcript proxies use `AND=min` and `OR=max` only as soft
condition evidence.

- Status: `{summary['status']}`
- Model gene mapping: {summary['model_genes_quantified']}/{summary['model_gene_count']}
- GPR reactions with every gene quantified: {summary['model_reactions']['all_gpr_genes_quantified']}/{summary['model_reactions']['with_gpr']}
- GPR reactions supported in both samples at TPM >= 0.1: {summary['model_reactions']['supported_both_tpm_ge_0_1']}

No reaction, metabolite, GPR, bound, compartment, or objective is changed.
Low expression in one condition is not interpreted as absence. Exact gene and
reaction expression tables remain under `data/processed/` as restricted
project-derived data.
"""
    report_dir.mkdir(parents=True, exist_ok=True)
    (report_dir / "README.md").write_text(readme, encoding="utf-8")
    return summary
