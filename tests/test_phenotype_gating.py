from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

from cobra import Metabolite, Model, Reaction


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.model_build.phenotype_gating import (  # noqa: E402
    close_import_direction,
    read_gate_config,
)


class PhenotypeGatingTests(unittest.TestCase):
    def test_positive_import_is_closed_but_reverse_export_is_retained(self) -> None:
        model = Model("transport")
        external = Metabolite("xyl[e]", compartment="e")
        internal = Metabolite("xyl[c]", compartment="c")
        reaction = Reaction("XYL_transport")
        reaction.bounds = (-1000.0, 1000.0)
        reaction.add_metabolites({external: -1.0, internal: 1.0})
        model.add_reactions([reaction])
        operation = close_import_direction(reaction, "xyl[e]")
        self.assertEqual(operation, "positive_flux_import_closed")
        self.assertEqual(reaction.bounds, (-1000.0, 0.0))

    def test_negative_import_is_closed_but_positive_export_is_retained(self) -> None:
        model = Model("transport")
        external = Metabolite("rib[e]", compartment="e")
        internal = Metabolite("rib[c]", compartment="c")
        reaction = Reaction("RIB_transport")
        reaction.bounds = (-1000.0, 1000.0)
        reaction.add_metabolites({internal: -1.0, external: 1.0})
        model.add_reactions([reaction])
        operation = close_import_direction(reaction, "rib[e]")
        self.assertEqual(operation, "negative_flux_import_closed")
        self.assertEqual(reaction.bounds, (0.0, 1000.0))

    def test_rejects_nontransport_reaction(self) -> None:
        model = Model("not_transport")
        external = Metabolite("xyl[e]", compartment="e")
        reaction = Reaction("EX_xyl")
        reaction.add_metabolites({external: -1.0})
        model.add_reactions([reaction])
        with self.assertRaisesRegex(ValueError, "not an external/internal"):
            close_import_direction(reaction, "xyl[e]")

    def test_gate_config_rejects_duplicate_transport_assignments(self) -> None:
        header = (
            "sugar_id\tsugar_class\texchange_reaction_id\t"
            "external_metabolite_id\tcarbon_atoms\ttransport_reaction_ids\t"
            "phenotype_status\tevidence_status\taction\t"
            "evidence_provenance\tinterpretation\n"
        )
        rows = (
            "a\thexose\tEX_a\ta[e]\t6\tT1\tunknown\tx\t"
            "close_import_pending_positive_evidence\tx\tx\n"
            "b\tpentose\tEX_b\tb[e]\t5\tT1\tnegative\tx\t"
            "close_import_confirmed_negative\tx\tx\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "gates.tsv"
            path.write_text(header + rows, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "more than one sugar"):
                read_gate_config(path)


if __name__ == "__main__":
    unittest.main()
