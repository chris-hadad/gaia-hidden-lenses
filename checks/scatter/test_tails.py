"""Analytic checks on artificial ranks and biases. No survey inputs."""

import math
import unittest
import shared  # noqa: F401
from scipy.stats import norm, chi2, ncx2
import tails as t


class Tails(unittest.TestCase):
    def test_one(self):
        a = t.cutoff(1) ** 0.5
        for m in (0.0, 0.5, 1.3):
            self.assertAlmostEqual(
                t.check(1, 0.9, m * m),
                norm.cdf((a - m) / 0.9) - norm.cdf((-a - m) / 0.9),
                places=11,
            )
        self.assertGreater(ncx2.sf(t.cutoff(10, 0.95), 10, 60), 0.999)
        self.assertLess(t.check(10, 1, 60), 1e-6)

    def test_rows(self):
        for r in (10, 15, 500, 2000, 2501):
            for sd in (0.9, 1.2):
                for miss in (0, 0.1, 12, 405):
                    t.check(r, sd, miss)
            self.assertAlmostEqual(t.check(r, t.critical_sd(r)), 0.8, places=10)
        self.assertIsNone(t.boundary(4, 0.97))
        self.assertGreater(t.boundary(1000, 0.8), 0)
        self.assertRaises(ValueError, t.power, 12, 0.8, -1)
        self.assertRaises(ValueError, t.cutoff, 0)
        self.assertRaises(ValueError, t.probability, 5, 0)
        self.assertRaises(ValueError, t.needed, 1.0)

    def test_spheres(self):
        # Counterexample to automatic optimality at arbitrary nonzero displacement.
        s = 0.6
        r = t.cutoff(1) ** 0.5

        def ratio(m):
            return math.exp(-(s**-2 - 1) * r * r / 2) * math.cosh(m * r / s**2)

        self.assertLess(ratio(0.2), 1)
        self.assertGreater(ratio(1), 1)
        self.assertLess(t.power(1, s, 1), 0.05)
        self.assertGreater(chi2.cdf(t.cutoff(4), 4), 0.04999)

    def test_reference(self):
        self.assertAlmostEqual(t.external(175, 200, 1)["power"], 0.05, places=10)
        self.assertEqual(
            t.needed(0.6), 1 + sum(t.power(r, 0.6) < 0.8 for r in range(1, 200))
        )
        self.assertRaises(ValueError, t.required_reference, 5, 0.98)
        lo, hi = t.required_reference(1000, 0.84)
        self.assertLess(lo["power"], 0.8)
        self.assertGreater(hi["power"], 0.8)

    def test_two_parts(self):
        for m in (1, 5, 10, 80):
            self.assertAlmostEqual(
                t.reserve(200, 0.87, m, 0.87**2, 2), t.check(200, 0.87, 2), places=10
            )
        self.assertLess(t.reserve(200, 0.9, 5), t.power(200, 0.9))
        self.assertLess(t.reserve(200, 0.9, 1, 2), t.reserve(200, 0.9, 1, 1))
        self.assertRaises(ValueError, t.reserve, 200, 0.9, 200)
