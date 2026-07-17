from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.reference_models.inventory import inventory_sbml  # noqa: E402


class ReferenceModelInventoryTests(unittest.TestCase):
    def test_level_two_notes_gene_rules(self) -> None:
        xml = """<sbml xmlns="http://www.sbml.org/sbml/level2" level="2" version="1">
        <model><listOfCompartments><compartment id="c"/></listOfCompartments>
        <listOfSpecies><species id="a"/><species id="b"/></listOfSpecies>
        <listOfReactions><reaction id="r"><notes><p xmlns="http://www.w3.org/1999/xhtml">
        GENE_ASSOCIATION: (Aurli1_1 and Aurli1_2)</p></notes></reaction></listOfReactions>
        </model></sbml>"""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "model.xml"
            path.write_text(xml, encoding="utf-8")
            result = inventory_sbml(path, model_id="x", source_url="https://example.org", accessed="2026-07-16")
        self.assertEqual(result["compartments"], 1)
        self.assertEqual(result["metabolites"], 2)
        self.assertEqual(result["reactions"], 1)
        self.assertEqual(result["gene_products_or_rule_tokens"], 2)

    def test_level_three_fbc_gene_products(self) -> None:
        xml = """<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
        xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" level="3" version="1">
        <model><fbc:listOfGeneProducts>
        <fbc:geneProduct fbc:id="G_A1" fbc:label="A1"/>
        <fbc:geneProduct fbc:id="G_A2" fbc:label="A2"/>
        </fbc:listOfGeneProducts></model></sbml>"""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "model.xml"
            path.write_text(xml, encoding="utf-8")
            result = inventory_sbml(
                path, model_id="x", source_url="https://example.org", accessed="2026-07-16"
            )
        self.assertEqual(result["gene_products_or_rule_tokens"], 2)


if __name__ == "__main__":
    unittest.main()
