from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from gsmm.qa.media import (  # noqa: E402
    AMINO_ACID_EXCHANGES, MEDIUM_SOURCE, all_medium_rows, encode_exchange_bounds, medium_rows,
    seed_uncertainty_rows,
)

sys.path.insert(0, str(REPO_ROOT / "scripts"))
from configure_hx308_stage1_media import (  # noqa: E402
    EXACT_PUFA_TARGETS, PUFA_TASK_MEDIUM, TASK_BY_MEDIUM, bind_tasks,
)


class MediaMappingTests(unittest.TestCase):
    def test_every_medium_has_finite_negative_uptake_bounds(self) -> None:
        for medium_id in MEDIUM_SOURCE:
            rows = medium_rows(medium_id)
            self.assertTrue(rows)
            self.assertEqual(len(rows), len({row["exchange_reaction_id"] for row in rows}))
            self.assertTrue(all(float(row["lower_bound"]) < 0 for row in rows))
            self.assertTrue(all(float(row["lower_bound"]) >= -1000 for row in rows))
            self.assertTrue(all(row["mapping_status"] == "ready" for row in rows))

    def test_sd_does_not_invent_amino_acid_supplementation(self) -> None:
        exchanges = {row["exchange_reaction_id"] for row in medium_rows("HX308_SD_GLC40")}
        self.assertFalse(exchanges & set(AMINO_ACID_EXCHANGES))

    def test_only_exact_dha_and_epa_tasks_reuse_seed_condition(self) -> None:
        self.assertEqual(EXACT_PUFA_TARGETS, {
            "DHA_SYNTHESIS": "c226(3)[c]",
            "EPA_SYNTHESIS": "c205(3)[c]",
        })
        self.assertEqual(PUFA_TASK_MEDIUM, "HX308_seed_v2")

        task_ids = set(TASK_BY_MEDIUM.values()) | set(EXACT_PUFA_TARGETS)
        bindings = [
            {
                "model_scope": "test", "task_id": task_id, "target_type": "", "target_ids": "",
                "condition_bounds": "", "mapping_status": "pending", "notes": "",
            }
            for task_id in sorted(task_ids)
        ]
        bindings.append({
            "model_scope": "test", "task_id": "DPA_SYNTHESIS", "target_type": "metabolite",
            "target_ids": "dpa", "condition_bounds": "", "mapping_status": "not_ready", "notes": "unchanged",
        })
        by_medium = {medium_id: medium_rows(medium_id) for medium_id in MEDIUM_SOURCE}
        bind_tasks(bindings, by_medium, model_scope="test", biomass_reaction="biomass")
        by_task = {row["task_id"]: row for row in bindings}
        seed_bounds = encode_exchange_bounds(by_medium["HX308_seed_v2"])
        for task_id, target_id in EXACT_PUFA_TARGETS.items():
            self.assertEqual(by_task[task_id]["target_ids"], target_id)
            self.assertEqual(by_task[task_id]["target_type"], "metabolite")
            self.assertEqual(by_task[task_id]["condition_bounds"], seed_bounds)
            self.assertEqual(by_task[task_id]["mapping_status"], "ready")
        self.assertEqual(by_task["DPA_SYNTHESIS"]["mapping_status"], "not_ready")
        self.assertEqual(by_task["DPA_SYNTHESIS"]["condition_bounds"], "")

    def test_complex_amino_acid_proxy_is_bounded_in_aggregate(self) -> None:
        for medium_id in ("HX308_GPYS_GLC50", "HX308_YPD_GLC20"):
            rows = {row["exchange_reaction_id"]: row for row in medium_rows(medium_id)}
            total = sum(-float(rows[reaction_id]["lower_bound"]) for reaction_id in AMINO_ACID_EXCHANGES)
            self.assertAlmostEqual(total, 1.0)

    def test_encoded_bounds_round_trip_shape(self) -> None:
        encoded = encode_exchange_bounds(all_medium_rows()[:3])
        self.assertEqual(encoded.count("="), 3)
        self.assertNotIn("inf", encoded.lower())

    def test_unresolved_trace_components_are_not_silently_enabled(self) -> None:
        unresolved = {row["component"]: row for row in seed_uncertainty_rows()}
        self.assertEqual(unresolved["manganese chloride"]["mapping_policy"], "not mapped")
        self.assertIn("intentionally not enabled", unresolved["sodium molybdate candidate"]["mapping_policy"])


if __name__ == "__main__":
    unittest.main()
