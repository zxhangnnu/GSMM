from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

try:
    import cobra
except ImportError:
    cobra = None

from gsmm.model_build.annotations import (  # noqa: E402
    AnnotationEvidencePaths,
    SBO_DEMAND_REACTION,
    SBO_EXCHANGE_REACTION,
    SBO_GENE,
    SBO_SIMPLE_CHEMICAL,
    SBO_SINK_REACTION,
    SBO_TRANSPORT_REACTION,
    classify_sbo,
    enrich_stage1_annotations,
)


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


@unittest.skipIf(cobra is None, "COBRApy is installed in .venv/modeling")
class Stage1AnnotationEnrichmentTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self) -> None:
        self.temp.cleanup()

    def test_sbo_classes_cover_gene_metabolite_transport_and_boundaries(self) -> None:
        from cobra import Metabolite, Model, Reaction

        model = Model("sbo")
        a_c = Metabolite("a_c", formula="C", compartment="c")
        a_e = Metabolite("a_e", formula="C", compartment="e")
        a_c.annotation["chebi"] = "1"
        a_e.annotation["chebi"] = "1"
        transport = Reaction("T")
        transport.add_metabolites({a_e: -1, a_c: 1})
        transport.gene_reaction_rule = "A1"
        model.add_reactions([transport])
        exchange = model.add_boundary(a_e, type="exchange", reaction_id="EX_a_e")
        demand = model.add_boundary(a_c, type="demand", reaction_id="DM_a_c")
        sink = model.add_boundary(a_c, type="sink", reaction_id="SK_a_c")
        rows = classify_sbo(model)
        by_id = {row["component_id"]: row for row in rows}
        self.assertEqual(transport.annotation["sbo"], SBO_TRANSPORT_REACTION)
        self.assertEqual(exchange.annotation["sbo"], SBO_EXCHANGE_REACTION)
        self.assertEqual(demand.annotation["sbo"], SBO_DEMAND_REACTION)
        self.assertEqual(sink.annotation["sbo"], SBO_SINK_REACTION)
        self.assertEqual(a_c.annotation["sbo"], SBO_SIMPLE_CHEMICAL)
        self.assertEqual(model.genes.A1.annotation["sbo"], SBO_GENE)
        self.assertEqual(by_id["T"]["category"], "transport")

    def test_homologs_are_provenance_not_false_hx_accessions(self) -> None:
        from cobra import Metabolite, Model, Reaction

        model = Model("evidence")
        a = Metabolite("a_c", formula="C", compartment="c")
        b = Metabolite("b_c", formula="C", compartment="c")
        reaction = Reaction("R1")
        reaction.add_metabolites({a: -1, b: 1})
        reaction.gene_reaction_rule = "A1"
        reaction.annotation["kegg.reaction"] = "R00001"
        reaction.annotation["hx308.gpr_decision_id"] = "D1"
        reaction.annotation["hx308.gpr_evidence_grade"] = "B_supported"
        model.add_reactions([reaction])

        ko = self.root / "ko.tsv"
        write_tsv(
            ko,
            [
                "gene_id", "ko_id", "sources", "evidence_status",
                "supplier_gene_relationship", "gene_level_supplier_vs_kofam_conflict",
                "kofam_threshold", "kofam_score", "kofam_score_to_threshold",
                "kofam_e_value", "excluded_from_metabolic_gpr",
            ],
            [
                {
                    "gene_id": gene,
                    "ko_id": ko_id,
                    "sources": "supplier;KofamScan",
                    "evidence_status": "cross_source_supported",
                    "supplier_gene_relationship": "concordant",
                    "gene_level_supplier_vs_kofam_conflict": "false",
                    "kofam_threshold": "1", "kofam_score": "2",
                    "kofam_score_to_threshold": "2", "kofam_e_value": "1e-20",
                    "excluded_from_metabolic_gpr": "false",
                }
                for gene, ko_id in (("A1", "K00001"), ("A2", "K00002"))
            ],
        )
        swiss = self.root / "swiss.tsv"
        write_tsv(
            swiss,
            [
                "gene_id", "swissprot_accession", "swissprot_sequence_id",
                "swissprot_title", "pident", "alignment_length", "query_length",
                "reference_length", "query_coverage_pct", "reference_coverage_pct",
                "evalue", "bitscore", "evidence_class",
            ],
            [
                {
                    "gene_id": "A1", "swissprot_accession": "P12345",
                    "swissprot_sequence_id": "sp|P12345|HOMOLOG",
                    "swissprot_title": "homolog", "pident": "80",
                    "alignment_length": "100", "query_length": "100",
                    "reference_length": "100", "query_coverage_pct": "100",
                    "reference_coverage_pct": "100", "evalue": "1e-50",
                    "bitscore": "200", "evidence_class": "strong_full_like",
                }
            ],
        )
        eggnog = self.root / "eggnog.tsv"
        eggnog.write_text(
            "## eggNOG-mapper test\n"
            "#query\tseed_ortholog\teggNOG_OGs\tKEGG_ko\n"
            "A1\t2759.TEST\tOG1@2759\tko:K00001\n"
            "A2\t2759.TEST2\tOG2@2759\tko:K00002\n",
            encoding="utf-8",
        )
        localization = self.root / "localization.tsv"
        write_tsv(
            localization,
            [
                "gene_id", "wolf_primary_compartment", "wolf_primary_score",
                "tmbed_signal_peptide", "tmbed_alpha_tm_count",
            ],
            [
                {
                    "gene_id": gene, "wolf_primary_compartment": "cytosol",
                    "wolf_primary_score": "10", "tmbed_signal_peptide": "false",
                    "tmbed_alpha_tm_count": "0",
                }
                for gene in ("A1", "A2")
            ],
        )
        candidates = self.root / "reactions.tsv"
        fields = [
            "gene_id", "mapping_basis", "ko_id", "ec_number",
            "kegg_reaction_id", "rhea_master_ids", "rhea_directed_ids",
            "rhea_definition", "rhea_equation_chebi", "rhea_direction_prior",
            "modelseed_reaction_ids", "modelseed_equation", "modelseed_status",
            "modelseed_reversibility_prior", "metacyc_ids",
            "metacyc_direction_priors", "chemistry_evidence",
            "functional_evidence", "candidate_grade", "direction_scope",
        ]
        write_tsv(
            candidates,
            fields,
            [
                {
                    "gene_id": "A1", "mapping_basis": "KO_to_KEGG_REACTION",
                    "ko_id": "K00001", "ec_number": "1.1.1.1",
                    "kegg_reaction_id": "R00001", "rhea_master_ids": "10000",
                    "rhea_directed_ids": "10001", "rhea_definition": "a = b",
                    "rhea_equation_chebi": "CHEBI:1 = CHEBI:2",
                    "rhea_direction_prior": "BI",
                    "modelseed_reaction_ids": "rxn00001",
                    "modelseed_equation": "a <=> b", "modelseed_status": "OK",
                    "modelseed_reversibility_prior": "=",
                    "metacyc_ids": "", "metacyc_direction_priors": "",
                    "chemistry_evidence": "rhea_curated",
                    "functional_evidence": "supplier;KofamScan",
                    "candidate_grade": "A_candidate",
                    "direction_scope": "database_prior_only",
                },
                {
                    "gene_id": "A2", "mapping_basis": "KO_to_KEGG_REACTION",
                    "ko_id": "K00002", "ec_number": "2.2.2.2",
                    "kegg_reaction_id": "R00002", "rhea_master_ids": "20000",
                    "rhea_directed_ids": "20001", "rhea_definition": "c = d",
                    "rhea_equation_chebi": "CHEBI:3 = CHEBI:4",
                    "rhea_direction_prior": "BI",
                    "modelseed_reaction_ids": "rxn00002",
                    "modelseed_equation": "c <=> d", "modelseed_status": "OK",
                    "modelseed_reversibility_prior": "=",
                    "metacyc_ids": "", "metacyc_direction_priors": "",
                    "chemistry_evidence": "rhea_curated",
                    "functional_evidence": "supplier;KofamScan",
                    "candidate_grade": "A_candidate",
                    "direction_scope": "database_prior_only",
                },
            ],
        )
        evidence = AnnotationEvidencePaths(
            ko, swiss, eggnog, localization, candidates
        )
        result = enrich_stage1_annotations(model, evidence)
        gene = model.genes.A1
        self.assertEqual(gene.annotation["kegg.orthology"], "K00001")
        self.assertEqual(
            gene.annotation["hx308.swissprot_homolog_accession"], "P12345"
        )
        self.assertNotIn("uniprot", gene.annotation)
        self.assertNotIn("ncbigene", gene.annotation)
        self.assertEqual(reaction.annotation["rhea"], "10000")
        self.assertEqual(reaction.annotation["seed.reaction"], "rxn00001")
        self.assertNotIn("ec-code", reaction.annotation)
        self.assertEqual(
            result["counts"]["reaction_candidate_genes_not_in_current_gpr"], 1
        )
        self.assertIn(
            "not a complete Stage 1",
            result["policy"]["coverage_boundary"],
        )
        roundtrip = self.root / "annotated.xml"
        cobra.io.write_sbml_model(model, str(roundtrip))
        reloaded = cobra.io.read_sbml_model(str(roundtrip))
        self.assertEqual(reloaded.genes.A1.annotation["sbo"], SBO_GENE)
        self.assertEqual(
            reloaded.genes.A1.annotation["hx308.swissprot_homolog_accession"],
            "P12345",
        )
        self.assertNotIn("uniprot", reloaded.genes.A1.annotation)
        self.assertEqual(reloaded.reactions.R1.annotation["rhea"], "10000")


if __name__ == "__main__":
    unittest.main()
