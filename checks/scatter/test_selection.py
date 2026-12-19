"""Independent synthetic checks of the retained-law game."""

import unittest
import shared  # noqa: F401
from math import sqrt, pi, exp
import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2
import selection as v


class Selection(unittest.TestCase):
    def test_overlap(self):
        for s in (0.9, 0.98):
            z, p = v.affinity(s)

            def f(x, sd):
                return exp(-x * x / (2 * sd * sd)) / sd / sqrt(2 * pi)

            def g(x):
                return min(f(x, 1), f(x, s))

            self.assertAlmostEqual(
                2 * (quad(g, 0, z)[0] + quad(g, z, np.inf)[0]), p, places=11
            )
            self.assertEqual(v.best(900, s, p)["upper"], 0.05)
            self.assertRaises(ValueError, v.clips, s, p)
            self.assertRaises(ValueError, v.affinity, 1.0)

    def test_pair(self):
        for s, p in [(0.9, 0.98), (0.95, 0.99)]:
            a, b = v.clips(s, p)

            def f(t, sd):
                return exp(-t * t / (2 * sd * sd)) / sd / sqrt(2 * pi)

            def lf(t, j):
                if j:
                    return min(f(t, s), f(t, 1) * f(sqrt(a), s) / f(sqrt(a), 1)) / p
                return min(f(t, 1), f(t, s) * f(sqrt(b), 1) / f(sqrt(b), s)) / p

            bins = 10
            low = v.lattice(s, p, a, b, bins, False)
            high = v.lattice(s, p, a, b, bins, True)
            for j in (0, 1):
                cuts = np.r_[
                    0.0, np.sqrt(a + (b - a) * (np.arange(bins) + 0.5) / bins), np.inf
                ]
                for k, (left, r) in enumerate(zip(cuts[:-1], cuts[1:], strict=True)):
                    # Split at the density change to avoid relying on its discovery.
                    splits = (
                        [left] + [x for x in (sqrt(a), sqrt(b)) if left < x < r] + [r]
                    )
                    mass = 2 * sum(
                        quad(lf, u, w, args=(j,))[0]
                        for u, w in zip(splits[:-1], splits[1:], strict=True)
                    )
                    self.assertAlmostEqual(mass, low[j, k], places=11)
            levels = np.sqrt(np.linspace(a, b, bins + 1))
            np.testing.assert_allclose(
                high[1] / high[0], [f(t, s) / f(t, 1) for t in levels]
            )
            for law in low, high:
                for block, conv in zip(law, v.sums(law, 7), strict=True):
                    d = np.ones(1)
                    for _ in range(7):
                        d = np.convolve(d, block)
                    np.testing.assert_allclose(d, conv, atol=1e-14)
            first = v.best(250, s, p, 16)
            last = v.best(250, s, p, 128)
            self.assertLessEqual(first["lower"], last["upper"])
            self.assertLessEqual(last["upper"], first["upper"] + 1e-10)
            self.assertGreater(last["lower"], first["lower"] - 1e-7)

    def test_monotone(self):
        import independent

        self.assertTrue(v.best(800, 0.91, 0.91, monotone=True)["overlap"])
        self.assertRaises(ValueError, v.clips, 0.91, 0.9, True)
        for p in (0.95, 0.965, 0.98):
            trial = v.best(800, 0.91, p, monotone=True)
            lo, hi = independent.interval(800, 0.91, trial)
            self.assertLess(lo, trial["upper"])
            self.assertGreater(hi, trial["lower"])
            self.assertEqual(trial["lower_radius"], 0.0)
            self.assertGreater(trial["lower"], v.best(800, 0.91, p)["upper"])
            self.assertGreater(v.shifted(800, 0.91, trial, 1.0)["power_floor"], 0.05)

    def test_trimmed_norm(self):
        # The total change in probability is at most 240 times the deleted fraction.
        n = 240
        c = chi2.ppf(0.05, n)
        value = v.naive(n, c, 0.999999999)
        self.assertAlmostEqual(value["size"], 0.05, places=6)
        self.assertGreater(v.naive(n, c, 0.96)["size"], 0.05)
        self.assertRaises(ValueError, v.naive, 1, c, 0.96)
