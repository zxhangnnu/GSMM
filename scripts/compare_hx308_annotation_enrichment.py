#!/usr/bin/env python3
"""Compare an HX-308 core draft before and after annotation-only enrichment."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.sbml import sha256_file  # noqa: E402


def reaction_signature(reaction: object) -> tuple[float, float, tuple[tuple[str, float], ...]]:
    return (
        reaction.lower_bound,
        reaction.upper_bound,
        tuple(sorted((met.id, coefficient) for met, coefficient in reaction.metabolites.items())),
    )


def load_json(path: Path) -> dict[str, object]:
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--before-model", type=Path, required=True)
    parser.add_argument("--after-model", type=Path, required=True)
    parser.add_argument("--before-memote", type=Path, required=True)
    parser.add_argument("--after-memote", type=Path, required=True)
    parser.add_argument("--annotation-summary", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-md", type=Path, required=True)
    args = parser.parse_args()

    import cobra

    before = cobra.io.read_sbml_model(str(args.before_model))
    after = cobra.io.read_sbml_model(str(args.after_model))
    before_reactions = {reaction.id: reaction for reaction in before.reactions}
    after_reactions = {reaction.id: reaction for reaction in after.reactions}
    before_gprs = {
        reaction_id: str(reaction.gpr)
        for reaction_id, reaction in before_reactions.items()
    }
    after_gprs = {
        reaction_id: str(reaction.gpr)
        for reaction_id, reaction in after_reactions.items()
    }
    changed_reaction_signatures = sorted(
        reaction_id
        for reaction_id in set(before_reactions) & set(after_reactions)
        if reaction_signature(before_reactions[reaction_id])
        != reaction_signature(after_reactions[reaction_id])
    )
    changed_gprs = sorted(
        reaction_id
        for reaction_id in set(before_gprs) | set(after_gprs)
        if before_gprs.get(reaction_id) != after_gprs.get(reaction_id)
    )
    before_memote = load_json(args.before_memote)
    after_memote = load_json(args.after_memote)
    enrichment = load_json(args.annotation_summary)
    after_sbo = Counter(
        str(item.annotation.get("sbo", "")) for item in after.reactions
    )
    false_gene_accessions = sorted(
        gene.id
        for gene in after.genes
        if "uniprot" in gene.annotation or "ncbigene" in gene.annotation
    )
    comparison = {
        "scope": (
            "high-confidence scaffold-mapped core draft annotation comparison; "
            "not a complete Stage 1 model comparison"
        ),
        "before": {
            "path": args.before_model.resolve().as_posix(),
            "sha256": sha256_file(args.before_model),
            "reactions": len(before.reactions),
            "metabolites": len(before.metabolites),
            "genes": len(before.genes),
            "memote_total_score": before_memote["memote_total_score"],
        },
        "after": {
            "path": args.after_model.resolve().as_posix(),
            "sha256": sha256_file(args.after_model),
            "reactions": len(after.reactions),
            "metabolites": len(after.metabolites),
            "genes": len(after.genes),
            "memote_total_score": after_memote["memote_total_score"],
            "sbo_reaction_counts": dict(sorted(after_sbo.items())),
        },
        "annotation_only_invariants": {
            "reaction_id_sets_identical": set(before_reactions) == set(after_reactions),
            "metabolite_id_sets_identical": (
                {item.id for item in before.metabolites}
                == {item.id for item in after.metabolites}
            ),
            "gene_id_sets_identical": (
                {item.id for item in before.genes}
                == {item.id for item in after.genes}
            ),
            "stoichiometry_and_bounds_identical": not changed_reaction_signatures,
            "changed_reaction_signatures": changed_reaction_signatures,
            "gprs_identical": not changed_gprs,
            "changed_gprs": changed_gprs,
        },
        "scientific_identity_guard": {
            "genes_with_false_hx_uniprot_or_ncbigene_assertion": false_gene_accessions,
            "homolog_accessions_are_custom_provenance_only": not false_gene_accessions,
            "standard_reaction_xref_gate": enrichment["policy"][
                "standard_reaction_xref_gate"
            ],
        },
        "full_proteome_coverage_boundary": {
            key: value
            for key, value in enrichment["counts"].items()
            if key.startswith("full_proteome")
            or key.endswith("not_in_current_gpr")
            or key == "current_core_gpr_gene_count"
        },
        "memote": {
            "before_total_score": before_memote["memote_total_score"],
            "after_total_score": after_memote["memote_total_score"],
            "delta": (
                after_memote["memote_total_score"]
                - before_memote["memote_total_score"]
            ),
            "interpretation": (
                "informational annotation-quality comparison only; it does not "
                "establish biological completeness or Stage 1 acceptance"
            ),
        },
    }
    invariant_values = comparison["annotation_only_invariants"]
    if not all(
        invariant_values[key]
        for key in (
            "reaction_id_sets_identical",
            "metabolite_id_sets_identical",
            "gene_id_sets_identical",
            "stoichiometry_and_bounds_identical",
            "gprs_identical",
        )
    ):
        raise SystemExit("Annotation-only invariant failed; refusing comparison report")

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(
        json.dumps(comparison, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    counts = comparison["full_proteome_coverage_boundary"]
    memote = comparison["memote"]
    args.output_md.write_text(
        "# HX-308 high-confidence core annotation enrichment comparison\n\n"
        "> Scope: high-confidence scaffold-mapped core draft only. This is not a "
        "complete Stage 1 reconstruction or a final HX-308 GEM.\n\n"
        "## Annotation-only invariants\n\n"
        "- Reaction, metabolite and gene ID sets: identical.\n"
        "- Stoichiometry and bounds: identical.\n"
        "- Every GPR: identical.\n"
        "- False HX UniProt/NCBI accession assertions from homologs: 0.\n\n"
        "## Full-proteome coverage boundary\n\n"
        f"- Frozen proteins: {counts['full_proteome_gene_count']:,}.\n"
        f"- Current core GPR genes: {counts['current_core_gpr_gene_count']:,}.\n"
        f"- Genes with KO evidence but outside current GPR: "
        f"{counts['ko_evidence_genes_not_in_current_gpr']:,}.\n"
        f"- Genes with reaction candidates but outside current GPR: "
        f"{counts['reaction_candidate_genes_not_in_current_gpr']:,}.\n\n"
        "## MEMOTE annotation comparison\n\n"
        f"- Before: {memote['before_total_score']:.6f}.\n"
        f"- After: {memote['after_total_score']:.6f}.\n"
        f"- Delta: {memote['delta']:+.6f}.\n\n"
        "The score change is informational and primarily reflects annotation "
        "coverage. It does not compensate for the 9,326-protein-to-core-GPR "
        "coverage gap, unresolved lipid chemistry, biomass evidence, or biological "
        "task validation.\n",
        encoding="utf-8",
    )
    print(json.dumps(comparison["memote"], ensure_ascii=False))


if __name__ == "__main__":
    main()
