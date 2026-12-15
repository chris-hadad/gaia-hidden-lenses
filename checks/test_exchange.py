"""Offline tests of the geometric examples and interval calculations."""

from fractions import Fraction as F
import itertools
import math
import unittest

import colours
import exchange as e


class Motion(unittest.TestCase):
    def test_total_and_angle(self):
        for branch, sign, day, psi in itertools.product(
            ("peak", "cross"), (-1, 1), (-6, -2, 0, 0.4, 1.5, 6), (0.0, 0.81, 4.7)
        ):
            p = e.copy(day, branch, impact=sign / 2)
            f, g = p["first"], p["second"]
            self.assertAlmostEqual(f + g, p["total"])
            projection = [math.cos(psi), math.sin(psi)]
            expected = 4 * (day * projection[0] + sign * 0.5 * projection[1]) / (day**2 + 2.25)
            measured = sum((f * a + g * b) * q for a, b, q in zip(p["left"], p["right"], projection)) / (
                f + g
            )
            self.assertAlmostEqual(expected, measured)
            self.assertLessEqual(abs(p["fraction"] - 0.5), p["half"] + 1.0e-12)

    def test_velocities(self):
        for b in ("peak", "cross"):
            for k in ("left", "right"):
                positions = [e.copy(t, b)[k] for t in (-5, 0, 5)]
                for a, m, z in zip(*positions):
                    self.assertAlmostEqual(a + z, 2 * m)
        self.assertAlmostEqual(e.copy(1.5)["fraction"], 0.5 + 4 / 45)
        self.assertAlmostEqual(e.copy(-1.5)["fraction"], 0.5 - 4 / 45)

    def test_both_minima(self):
        # Independent extrema of (a P + Q t)/(t^2+a) over a symmetric interval.
        winners = set()
        for impact in (0.25, 0.5, 1.0, 2.0):
            a = impact**2 + 2
            for x in (1.0, 1.25, 2.0, 4.0):
                span = x * math.sqrt(a)
                costs = e.prices(4, impact, span, 25)
                winners.add(costs[0] < costs[1])
                vals = []
                for j in range(201):
                    angle = math.pi * j / 400
                    p, q = math.cos(angle) / math.sqrt(a), math.sin(angle)
                    gap = max(math.hypot(p * t + q, impact * (p - q * t / a)) for t in (-span, span))
                    tests = [-span, 0, span]
                    if q:
                        tests += [a * (-p + s / math.sqrt(a)) / q for s in (-1, 1)]
                    ratios = [(a * p + q * t) / (t * t + a) for t in tests if abs(t) <= span]
                    vals.append((max(ratios) - min(ratios)) * gap * 4 / 50)
                self.assertAlmostEqual(min(costs), min(vals))
        self.assertEqual(len(winners), 2)

    def test_limits(self):
        for kwargs in (dict(impact=0), dict(span=0.1), dict(limit=0), dict(limit=3), dict(radius=0)):
            with self.assertRaises(ValueError):
                e.copy(0.5, **kwargs)
        with self.assertRaises(ValueError):
            e.copy(7.0)
        self.assertEqual(e.annual_rank(F(1, 10)), (7, 4, 11))


class Flux(unittest.TestCase):
    def test_synthetic(self):
        # No measurement error. Pair mixtures, then three independent spectra.
        def exact(a, b, c):
            return [(F(y), F(0)) for y in (a, b, c)]

        a = exact(1, 1, 1)
        b = exact(2, 1, 3)
        self.assertTrue(colours.feasible([a, b, exact(3, 2, 4)], 0))
        self.assertFalse(colours.feasible([a, b, exact(3, 2, 5)], 0))
        self.assertTrue(colours.feasible([a, b], 0))

    def test_boundary(self):
        # The first two exact rows force G = BP. The last box must reach that plane.
        rows = [[(F(v), F(0)) for v in row] for row in [(1, 1, 1), (2, 2, 1)]]
        rows.append([(F(3), F(1)), (F(5), F(1)), (F(7), F(0))])
        for p in itertools.permutations(range(3)):
            r = [[row[i] for i in p] for row in rows]
            self.assertFalse(colours.feasible(r, F(999, 1000)))
            self.assertTrue(colours.feasible(r, F(1)))
            self.assertEqual(colours.minimum(r), 1000)

    def test_flags(self):
        common = dict(transit_acq_flags=8192 + 32, transit_proc_flags=48)
        al = dict(common, blended=False, multipeak=False, used_by_agis_al=[True] * 10)
        raw = dict(common, xp_ccd_info_flags=[0, 0], phot_ccd_proc_flags=[0] * 12)
        self.assertEqual(colours.passes(al, raw), ["primary", "mean_flags", "strict"])
        self.assertFalse(colours.passes(dict(al, blended=True), raw))
        self.assertFalse(colours.passes(al, dict(raw, xp_ccd_info_flags=[1, 0])))
        self.assertFalse(colours.passes(al, dict(raw, transit_acq_flags=8192 + 33)))
        for bit in (6, 7):
            self.assertEqual(
                colours.passes(al, dict(raw, phot_ccd_proc_flags=[0] * 10 + [1 << bit, 0])), ["primary"]
            )
        self.assertFalse(colours.passes(al, dict(raw, phot_ccd_proc_flags=[0] * 11 + [8192])))

    def test_tables(self):
        x, y = [1.0, 1.5, 3.0], [1.0, 2.0, 8.0]
        for value, result in [(-2.0, 1.0), (1.5, 2.0), (2.0, 4.0), (6.0, 8.0)]:
            self.assertAlmostEqual(colours.additional((x, y), value), result)
        self.assertIsNone(colours.rate(None, {}))


if __name__ == "__main__":
    unittest.main()
