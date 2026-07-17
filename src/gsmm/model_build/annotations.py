"""Evidence-conservative SBML annotations for the HX-308 Stage 1 model.

Swiss-Prot and eggNOG accessions are stored in HX-308 provenance fields and
are never emitted as UniProt or NCBI identifiers for the HX-308 gene product.
"""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


SBO_BIOCHEMICAL_REACTION = "SBO:0000176"
SBO_TRANSPORT_REACTION = "SBO:0000185"
SBO_SIMPLE_CHEMICAL = "SBO:0000247"
SBO_GENE = "SBO:0000243"
SBO_EXCHANGE_REACTION = "SBO:0000627"
SBO_DEMAND_REACTION = "SBO:0000628"
SBO_SINK_REACTION = "SBO:0000632"
TRANSPORT_SBO_TERMS = {
    SBO_TRANSPORT_REACTION,
    "SBO:0000588", "SBO:0000587", "SBO:0000655", "SBO:0000654",
    "SBO:0000660", "SBO:0000659", "SBO:0000657", "SBO:0000658",
}


@dataclass(frozen=True)
class AnnotationEvidencePaths:
    """Frozen evidence inputs used only for annotation enrichment."""

    ko_consensus: Path
    swissprot_homology: Path
    eggnog_annotations: Path
    localization_topology: Path
    reaction_candidates: Path

    def as_dict(self) -> dict[str, Path]:
        return {
            "ko_consensus": self.ko_consensus,
            "swissprot_homology": self.swissprot_homology,
            "eggnog_annotations": self.eggnog_annotations,
            "localization_topology": self.localization_topology,
            "reaction_candidates": self.reaction_candidates,
        }


def _values(value: object, separator: str = ";") -> list[str]:
    if value is None:
        return []
    if isinstance(value, (list, tuple, set)):
        return sorted({str(item).strip() for item in value if str(item).strip()})
    return sorted({item.strip() for item in str(value).split(separator) if item.strip()})


def _read_tsv(path: Path, *, comments: bool = False) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        if comments:
            lines = (line for line in handle if not line.startswith("##"))
            reader = csv.DictReader(lines, delimiter="\t")
            if reader.fieldnames:
                reader.fieldnames = [field.removeprefix("#") for field in reader.fieldnames]
        else:
            reader = csv.DictReader(handle, delimiter="\t")
        return [{key: (value or "").strip() for key, value in row.items()} for row in reader]


def _set_annotation(
    component: object,
    key: str,
    values: Iterable[str] | str,
    *,
    separator: str = ";",
) -> None:
    normalized = _values(values, separator=separator)
    if normalized:
        component.annotation[key] = normalized[0] if len(normalized) == 1 else normalized


def _transport_by_formula(reaction: object) -> bool:
    """Mirror MEMOTE's formula-based transport definition without importing it."""
    if len(reaction.compartments) < 2:
        return False
    formulas = [met.formula for met in reaction.metabolites]
    if not formulas or any(formula is None for formula in formulas):
        return False
    reactant_formulas = {met.formula for met in reaction.reactants}
    product_formulas = {met.formula for met in reaction.products}
    transported = reactant_formulas & product_formulas
    compartment_elements: dict[str, Counter[str]] = defaultdict(Counter)
    for metabolite, coefficient in reaction.metabolites.items():
        for element, count in metabolite.elements.items():
            compartment_elements[metabolite.compartment][element] += count * coefficient
    delta: Counter[str] = Counter()
    for elements in compartment_elements.values():
        delta.update(elements)
    nonzero = {element: abs(value) for element, value in delta.items() if value}
    if transported == {"H"} and list(nonzero) == ["H"]:
        return False
    return bool(sum(nonzero.values()))


def _transport_by_annotation(reaction: object) -> bool:
    def identities(metabolites: Iterable[object]) -> set[tuple[str, str]]:
        output: set[tuple[str, str]] = set()
        for metabolite in metabolites:
            for key, value in metabolite.annotation.items():
                if key == "sbo" or value is None:
                    continue
                for item in _values(value):
                    output.add((key, item))
        return output

    return bool(identities(reaction.reactants) & identities(reaction.products))


def classify_sbo(model: object) -> list[dict[str, str]]:
    """Assign appropriate SBO terms without changing model chemistry."""
    for metabolite in model.metabolites:
        metabolite.annotation["sbo"] = SBO_SIMPLE_CHEMICAL
    for gene in model.genes:
        gene.annotation["sbo"] = SBO_GENE

    exchanges = set(model.exchanges)
    demands = set(model.demands)
    sinks = set(model.sinks)
    boundary = exchanges | demands | sinks
    rows: list[dict[str, str]] = []
    for reaction in model.reactions:
        previous_values = _values(reaction.annotation.get("sbo"))
        previous = previous_values[0] if len(previous_values) == 1 else ""
        if reaction in exchanges:
            assigned, category = SBO_EXCHANGE_REACTION, "exchange"
        elif reaction in demands:
            assigned, category = SBO_DEMAND_REACTION, "demand"
        elif reaction in sinks:
            assigned, category = SBO_SINK_REACTION, "sink"
        elif previous == "SBO:0000629":
            assigned, category = previous, "biomass"
        elif previous == "SBO:0000630":
            assigned, category = previous, "maintenance"
        else:
            already_transport = previous in TRANSPORT_SBO_TERMS
            detected_transport = (
                reaction not in boundary
                and len(reaction.compartments) >= 2
                and (_transport_by_formula(reaction) or _transport_by_annotation(reaction))
            )
            if already_transport or detected_transport:
                assigned, category = SBO_TRANSPORT_REACTION, "transport"
            else:
                assigned, category = SBO_BIOCHEMICAL_REACTION, "biochemical"
        reaction.annotation["sbo"] = assigned
        rows.append({
            "component_type": "reaction",
            "component_id": reaction.id,
            "category": category,
            "previous_sbo": previous,
            "assigned_sbo": assigned,
            "changed": str(previous != assigned).lower(),
        })
    return rows


def _index_first(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row[key]: row for row in rows if row.get(key)}


def attach_gene_evidence(model: object, evidence: AnnotationEvidencePaths) -> list[dict[str, str]]:
    """Attach direct HX evidence and explicitly labelled homolog evidence."""
    ko_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _read_tsv(evidence.ko_consensus):
        ko_rows[row["gene_id"]].append(row)
    swiss = _index_first(_read_tsv(evidence.swissprot_homology), "gene_id")
    eggnog = _index_first(_read_tsv(evidence.eggnog_annotations, comments=True), "query")
    localization = _index_first(_read_tsv(evidence.localization_topology), "gene_id")

    gene_decisions: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for reaction in model.reactions:
        decision = str(reaction.annotation.get("hx308.gpr_decision_id", ""))
        if not decision:
            continue
        grade = str(reaction.annotation.get("hx308.gpr_evidence_grade", ""))
        for gene in reaction.genes:
            gene_decisions[gene.id].append((decision, reaction.id, grade))

    report: list[dict[str, str]] = []
    for gene in model.genes:
        gene.annotation["sbo"] = SBO_GENE
        kos = ko_rows.get(gene.id, [])
        if kos:
            _set_annotation(gene, "kegg.orthology", [row["ko_id"] for row in kos])
            _set_annotation(gene, "hx308.ko_evidence_status", [row["evidence_status"] for row in kos])
            _set_annotation(gene, "hx308.ko_evidence_source", [row["sources"] for row in kos])
            gene.annotation["hx308.ko_evidence_record"] = (
                f"{evidence.ko_consensus.as_posix()}#{gene.id}"
            )
        hit = swiss.get(gene.id)
        if hit:
            # This is a homolog accession, never an accession assigned to HX-308 itself.
            gene.annotation["hx308.swissprot_homolog_accession"] = hit["swissprot_accession"]
            gene.annotation["hx308.swissprot_homology_class"] = hit["evidence_class"]
            gene.annotation["hx308.swissprot_homolog_identity_pct"] = hit["pident"]
            gene.annotation["hx308.swissprot_homolog_query_coverage_pct"] = hit["query_coverage_pct"]
            gene.annotation["hx308.swissprot_homolog_reference_coverage_pct"] = hit["reference_coverage_pct"]
            gene.annotation["hx308.swissprot_homology_evalue"] = hit["evalue"]
            gene.annotation["hx308.swissprot_homology_record"] = (
                f"data/processed/hx308/annotation/hx308_swissprot_best_hits.tsv#{gene.id}"
            )
        egg = eggnog.get(gene.id)
        if egg:
            _set_annotation(gene, "hx308.eggnog_seed_ortholog", egg.get("seed_ortholog", ""))
            _set_annotation(gene, "hx308.eggnog_orthologous_groups", egg.get("eggNOG_OGs", ""))
            _set_annotation(gene, "hx308.eggnog_kegg_ko", egg.get("KEGG_ko", ""), separator=",")
            gene.annotation["hx308.eggnog_version"] = "eggNOG-mapper_2.1.15;eggNOG_5.0.2"
            gene.annotation["hx308.eggnog_evidence_record"] = (
                "data/processed/hx308/annotation/eggnog_v2_1_15_ram_final/"
                f"hx308.emapper.annotations#{gene.id}"
            )
        loc = localization.get(gene.id)
        if loc:
            gene.annotation["hx308.localization_primary_compartment"] = loc["wolf_primary_compartment"]
            gene.annotation["hx308.localization_primary_score"] = loc["wolf_primary_score"]
            gene.annotation["hx308.topology_signal_peptide"] = loc["tmbed_signal_peptide"]
            gene.annotation["hx308.topology_alpha_tm_count"] = loc["tmbed_alpha_tm_count"]
            gene.annotation["hx308.localization_topology_record"] = (
                f"data/processed/hx308/localization/hx308_localization_topology.tsv#{gene.id}"
            )
        if gene_decisions.get(gene.id):
            _set_annotation(
                gene, "hx308.accepted_gpr_decision_id",
                [row[0] for row in gene_decisions[gene.id]],
            )
            _set_annotation(
                gene, "hx308.accepted_gpr_reaction_id",
                [row[1] for row in gene_decisions[gene.id]],
            )
            _set_annotation(
                gene, "hx308.accepted_gpr_evidence_grade",
                [row[2] for row in gene_decisions[gene.id]],
            )

        report.append({
            "gene_id": gene.id,
            "ko_ids": ";".join(_values(gene.annotation.get("kegg.orthology"))),
            "swissprot_homolog_accession": str(
                gene.annotation.get("hx308.swissprot_homolog_accession", "")
            ),
            "eggnog_seed_ortholog": str(gene.annotation.get("hx308.eggnog_seed_ortholog", "")),
            "localization": str(gene.annotation.get("hx308.localization_primary_compartment", "")),
            "accepted_gpr_decision_count": str(len(gene_decisions.get(gene.id, []))),
            "homolog_accession_not_asserted_as_hx_uniprot": "true",
        })
    return report


def attach_exact_reaction_crossreferences(
    model: object,
    evidence: AnnotationEvidencePaths,
) -> list[dict[str, str]]:
    """Add standard xrefs only through the strongest exact-chemistry intersection.

    A row must be an A-grade, cross-source KO-to-KEGG mapping with curated
    Rhea chemistry. The same HX gene must occur in the accepted GPR and the
    same KEGG reaction must already annotate the frozen chemistry scaffold.
    Ambiguous mappings remain custom provenance, not standard accessions.
    """
    by_kegg: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _read_tsv(evidence.reaction_candidates):
        if (
            row["mapping_basis"] == "KO_to_KEGG_REACTION"
            and row["candidate_grade"] == "A_candidate"
            and row["chemistry_evidence"] == "rhea_curated"
            and row["kegg_reaction_id"]
        ):
            by_kegg[row["kegg_reaction_id"]].append(row)

    report: list[dict[str, str]] = []
    for reaction in model.reactions:
        kegg_ids = set(_values(reaction.annotation.get("kegg.reaction")))
        gene_ids = {gene.id for gene in reaction.genes}
        matched = [
            row for kegg in kegg_ids for row in by_kegg.get(kegg, [])
            if row["gene_id"] in gene_ids
        ]
        if not matched:
            continue
        rhea_ids = sorted({
            item for row in matched for item in _values(row["rhea_master_ids"])
        })
        modelseed_ids = sorted({
            item for row in matched for item in _values(row["modelseed_reaction_ids"])
        })
        modelseed_statuses = sorted({
            item for row in matched for item in _values(row["modelseed_status"])
        })
        if len(rhea_ids) == 1:
            _set_annotation(reaction, "rhea", rhea_ids)
            rhea_assertion = "standard_exact_singleton"
        else:
            rhea_assertion = "not_asserted_ambiguous"
        if len(modelseed_ids) == 1 and modelseed_statuses == ["OK"]:
            _set_annotation(reaction, "seed.reaction", modelseed_ids)
            modelseed_assertion = "standard_exact_singleton_OK"
        else:
            modelseed_assertion = "not_asserted_ambiguous_or_non_OK"
        evidence_keys = sorted({
            f"{row['gene_id']}:{row['ko_id']}:{row['kegg_reaction_id']}" for row in matched
        })
        _set_annotation(reaction, "hx308.exact_reaction_mapping_evidence", evidence_keys)
        reaction.annotation["hx308.exact_reaction_mapping_record"] = (
            f"{evidence.reaction_candidates.as_posix()}#"
            + ";".join(evidence_keys)
        )
        if len(rhea_ids) != 1:
            _set_annotation(reaction, "hx308.ambiguous_rhea_candidates", rhea_ids)
        if modelseed_assertion != "standard_exact_singleton_OK":
            _set_annotation(
                reaction, "hx308.ambiguous_modelseed_candidates", modelseed_ids
            )
        report.append({
            "reaction_id": reaction.id,
            "accepted_gpr_genes": ";".join(sorted(gene_ids)),
            "matched_kegg_reaction_ids": ";".join(sorted(kegg_ids)),
            "matched_hx_ko_evidence": ";".join(evidence_keys),
            "rhea_candidates": ";".join(rhea_ids),
            "rhea_assertion": rhea_assertion,
            "modelseed_candidates": ";".join(modelseed_ids),
            "modelseed_statuses": ";".join(modelseed_statuses),
            "modelseed_assertion": modelseed_assertion,
            "kegg_ec_policy": "preserve_scaffold_xrefs;do_not_add_broad_KO_EC",
        })
    return report


def enrich_stage1_annotations(
    model: object,
    evidence: AnnotationEvidencePaths,
) -> dict[str, object]:
    """Apply enrichment and return row-level and aggregate audit results."""
    missing = [name for name, path in evidence.as_dict().items() if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing annotation evidence inputs: {missing}")
    sbo_rows = classify_sbo(model)
    gene_rows = attach_gene_evidence(model, evidence)
    reaction_rows = attach_exact_reaction_crossreferences(model, evidence)
    model_gene_ids = {gene.id for gene in model.genes}
    ko_gene_ids = {
        row["gene_id"] for row in _read_tsv(evidence.ko_consensus) if row["gene_id"]
    }
    swiss_gene_ids = {
        row["gene_id"] for row in _read_tsv(evidence.swissprot_homology)
        if row["gene_id"]
    }
    eggnog_gene_ids = {
        row["query"] for row in _read_tsv(evidence.eggnog_annotations, comments=True)
        if row["query"]
    }
    localization_gene_ids = {
        row["gene_id"] for row in _read_tsv(evidence.localization_topology)
        if row["gene_id"]
    }
    reaction_candidate_gene_ids = {
        row["gene_id"] for row in _read_tsv(evidence.reaction_candidates)
        if row["gene_id"]
    }
    categories = Counter(row["category"] for row in sbo_rows)
    return {
        "policy": {
            "homolog_identity_boundary": (
                "Swiss-Prot/eggNOG accessions are homolog evidence only; "
                "no HX UniProt/NCBI accession is asserted"
            ),
            "standard_reaction_xref_gate": (
                "accepted GPR gene AND same scaffold KEGG reaction AND A_candidate "
                "cross-source KO/Rhea chemistry; Rhea/ModelSEED standard accessions "
                "require a singleton, ModelSEED additionally requires status OK"
            ),
            "kegg_ec_policy": (
                "preserve frozen scaffold xrefs; do not add broad KO-level EC assignments"
            ),
            "coverage_boundary": (
                "This is a high-confidence scaffold-mapped core draft, not a complete "
                "Stage 1 reconstruction. Full-proteome evidence outside current GPRs "
                "remains in candidate ledgers."
            ),
        },
        "counts": {
            "full_proteome_gene_count": len(localization_gene_ids),
            "current_core_gpr_gene_count": len(model_gene_ids),
            "full_proteome_genes_with_ko": len(ko_gene_ids),
            "ko_evidence_genes_not_in_current_gpr": len(ko_gene_ids - model_gene_ids),
            "full_proteome_genes_with_swissprot_homolog": len(swiss_gene_ids),
            "full_proteome_genes_with_eggnog_annotation": len(eggnog_gene_ids),
            "full_proteome_genes_with_reaction_candidate": len(
                reaction_candidate_gene_ids
            ),
            "reaction_candidate_genes_not_in_current_gpr": len(
                reaction_candidate_gene_ids - model_gene_ids
            ),
            "metabolites_sbo_simple_chemical": len(model.metabolites),
            "gene_products_sbo_gene": len(model.genes),
            "sbo_reaction_categories": dict(sorted(categories.items())),
            "sbo_reactions_changed": sum(row["changed"] == "true" for row in sbo_rows),
            "genes_with_ko": sum(bool(row["ko_ids"]) for row in gene_rows),
            "genes_with_swissprot_homolog": sum(
                bool(row["swissprot_homolog_accession"]) for row in gene_rows
            ),
            "genes_with_eggnog": sum(bool(row["eggnog_seed_ortholog"]) for row in gene_rows),
            "genes_with_localization": sum(bool(row["localization"]) for row in gene_rows),
            "reactions_passing_exact_mapping_gate": len(reaction_rows),
            "reactions_with_standard_rhea_added": sum(
                row["rhea_assertion"] == "standard_exact_singleton"
                for row in reaction_rows
            ),
            "reactions_with_standard_modelseed_added": sum(
                row["modelseed_assertion"] == "standard_exact_singleton_OK"
                for row in reaction_rows
            ),
        },
        "sbo_rows": sbo_rows,
        "gene_rows": gene_rows,
        "reaction_rows": reaction_rows,
    }


def write_annotation_enrichment_report(
    result: dict[str, object],
    directory: Path,
) -> list[Path]:
    directory.mkdir(parents=True, exist_ok=True)
    outputs: list[Path] = []
    for key, filename in (
        ("sbo_rows", "sbo_assignments.tsv"),
        ("gene_rows", "gene_evidence_annotations.tsv"),
        ("reaction_rows", "exact_reaction_xref_annotations.tsv"),
    ):
        rows = result[key]
        path = directory / filename
        if rows:
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=list(rows[0]),
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writeheader()
                writer.writerows(rows)
        else:
            path.write_text("\n", encoding="utf-8")
        outputs.append(path)
    summary = directory / "annotation_enrichment.json"
    summary.write_text(
        json.dumps(
            {"policy": result["policy"], "counts": result["counts"]},
            ensure_ascii=False,
            indent=2,
        ) + "\n",
        encoding="utf-8",
    )
    outputs.append(summary)
    return outputs
