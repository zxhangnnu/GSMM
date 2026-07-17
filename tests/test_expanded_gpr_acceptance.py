from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.gpr.expanded_acceptance import (  # noqa: E402
    choose_leaf_candidate,
    gpr_to_dnf_branches,
    localization_compatible,
    render_dnf,
)


class ExpandedGPRAcceptanceTests(unittest.TestCase):
    def test_true_dnf_keeps_only_complete_boolean_branches(self) -> None:
        branches = gpr_to_dnf_branches("T1 and (T2 or T3)")
        self.assertEqual(branches, [frozenset({"T1", "T2"}), frozenset({"T1", "T3"})])
        mapping = {"T1": "A1", "T2": "A2"}
        complete = [{mapping[leaf] for leaf in branch} for branch in branches if branch <= set(mapping)]
        self.assertEqual(render_dnf(complete), "A1 and A2")

    def test_original_or_can_keep_two_independently_complete_isoenzyme_branches(self) -> None:
        branches = gpr_to_dnf_branches("T1 or (T2 and T3)")
        mapping = {"T1": "A1", "T2": "A2", "T3": "A3"}
        complete = [{mapping[leaf] for leaf in branch} for branch in branches]
        self.assertEqual(render_dnf(complete), "A1 or (A2 and A3)")

    def test_candidate_choice_never_turns_same_ko_paralogs_into_or(self) -> None:
        candidate, reason = choose_leaf_candidate([
            {"hx_gene_id": "A1", "aurli_rbh_convergence": False, "ko_eggnog_swiss_convergence": True},
            {"hx_gene_id": "A2", "aurli_rbh_convergence": False, "ko_eggnog_swiss_convergence": True},
        ])
        self.assertIsNone(candidate)
        self.assertEqual(reason, "multiple_multi_source_paralogs")
        selected, _ = choose_leaf_candidate([
            {"hx_gene_id": "A1", "aurli_rbh_convergence": True, "ko_eggnog_swiss_convergence": False},
            {"hx_gene_id": "A2", "aurli_rbh_convergence": False, "ko_eggnog_swiss_convergence": True},
        ])
        self.assertEqual(selected["hx_gene_id"], "A1")

    def test_noncytosolic_localization_needs_positive_evidence(self) -> None:
        base = {
            "contains_unknown_residue": "false", "tmbed_signal_peptide": "false",
            "tmbed_any_tm": "false", "tmbed_multipass": "false",
        }
        self.assertFalse(localization_compatible(("m",), {**base, "wolf_primary_compartment": "cytosol"})[0])
        self.assertTrue(localization_compatible(("m",), {**base, "wolf_primary_compartment": "mitochondrion"})[0])
        self.assertFalse(localization_compatible(("e",), {**base, "wolf_primary_compartment": "extracellular"})[0])
        self.assertTrue(localization_compatible(("e",), {**base, "wolf_primary_compartment": "extracellular", "tmbed_signal_peptide": "true"})[0])


if __name__ == "__main__":
    unittest.main()
