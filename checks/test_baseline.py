"""Fast tests of the two-window study. No optional libraries required."""

import math
import unittest
from pathlib import Path
from unittest.mock import patch

try:
    from .baseline import common, summary, figure
    from .baseline.distance import ceiling
except ImportError:
    from baseline import common, summary, figure
    from baseline.distance import ceiling


class Baselines(unittest.TestCase):
    def test_comparison(self):
        r = summary.check()
        self.assertEqual(r["checked"], 126)
        for high, low in r["projection_upper_and_fit_lower"].values():
            self.assertLess(high, 0.71)
            self.assertGreater(low, 0.83)
        self.assertGreater(r["state_overlap"], 0.804)

    def test_selection(self):
        self.assertEqual(summary.lost_fraction(1), 0.0)
        self.assertLess(summary.lost_fraction(1.15), 0.2)
        self.assertGreater(summary.lost_fraction(1.16), 0.2)
        for i in range(301):
            r = 1 + i / 1000
            q = (1 - 2 / (1 + r * r)) / 0.9
            v = 1 - 2 * (math.acos(q) - q * math.sqrt(1 - q * q)) / math.pi
            self.assertAlmostEqual(summary.lost_fraction(r), v, 13)

    def test_boundaries(self):
        self.assertAlmostEqual(ceiling(0, 800), 0.01, 12)
        self.assertEqual(ceiling(4, 800), 1.0)
        for bad in [-1, float("inf"), float("nan")]:
            with self.assertRaises(ValueError):
                ceiling(bad, 800)

    def test_figures(self):
        table = figure.check()
        self.assertEqual(table["long"]["reduced"], 93.72)
        self.assertEqual(table["short"]["project"], 65.70)
        self.assertEqual(table["one"][1][2], 649)
        self.assertIsNone(table["one"][-1][2])

    def test_corruption(self):
        with patch.object(Path, "read_bytes", return_value=b"{}"):
            with self.assertRaisesRegex(ValueError, "Changed"):
                common.load("prices")
