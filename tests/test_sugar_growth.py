from __future__ import annotations

import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from gsmm.qa.sugar_growth import FLUX_TOLERANCE  # noqa: E402


class SugarGrowthTests(unittest.TestCase):
    def test_growth_threshold_is_stricter_than_solver_zero(self) -> None:
        self.assertEqual(FLUX_TOLERANCE, 1e-7)
        self.assertFalse(1e-8 > FLUX_TOLERANCE)
        self.assertTrue(1e-6 > FLUX_TOLERANCE)


if __name__ == "__main__":
    unittest.main()
