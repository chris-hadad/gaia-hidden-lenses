"""Independent identities, guard failures and reader behavior."""

import json
from fractions import Fraction
import math
from pathlib import Path
import unittest
from check_pulse import (
    GRID,
    SPANS,
    Z,
    M,
    action,
    distance,
    evolving,
    map_difference,
    prove,
)
from intervals import PI, S, cos_of_pi, exp_pos, normal, ratio, scalar
from flash import bins, grazing, reading, pulse


class Pulse(unittest.TestCase):
    def test_two_step_constructions(self):
        from plateau import matches, verify

        first = verify()
        self.assertTrue(0.000358 < first["flank"] / 2 < 0.00035801)
        self.assertAlmostEqual(first["full_duration"], 160.3971693163)
        for width in range(8, 65, 2):
            r = matches(width)
            for row in r["complete"]:
                self.assertAlmostEqual(row["shifted_pulse"], row["shifted_plateau"], 13)
                if abs(row["time"]) > 64:
                    self.assertLess(abs(row["pulse"]) / 2, 0.00051)
            if width == 64:
                self.assertAlmostEqual(r["shifted_area"], 5.12, 12)

    def test_arithmetic(self):
        for a in (-29, -2, 0, 1, 17):
            for n in (3, 7, 100):
                u = ratio(a, n)
                v = ratio(17, 11)
                for expr, value in [
                    (u * v, Fraction(17 * a, 11 * n)),
                    (u / v, Fraction(11 * a, 17 * n)),
                    (v - u, Fraction(17, 11) - Fraction(a, n)),
                ]:
                    self.assertLessEqual(expr.lo, value * S)
                    self.assertGreaterEqual(expr.hi, value * S)
        with self.assertRaises(ValueError):
            scalar(1) / scalar(0)
        with self.assertRaises(ValueError):
            scalar(-1).root()
        with self.assertRaises(TypeError):
            scalar(0.3)
        with self.assertRaises(ValueError):
            exp_pos(scalar(17))

    def test_constants(self):
        self.assertEqual(
            PI.display(18), ["3.141592653589793238", "3.141592653589793239"]
        )
        for i, n, q in [(1, 3, S // 2), (2, 3, -S // 2), (1, 2, 0), (2, 1, S)]:
            c = cos_of_pi(i, n)
            self.assertLessEqual(c.lo, q)
            self.assertGreaterEqual(c.hi, q)
        self.assertEqual(M, 3225600)
        self.assertLess(abs(normal(-Z[1]).middle() * M - 0.05), 1.0e-11)
        self.assertAlmostEqual(SPANS[1].middle() / SPANS[0].middle(), 0.65501105836, 10)

    def test_sky(self):
        with self.assertRaises(ValueError):
            map_difference([[1535, 0]], [0], SPANS[0])
        with self.assertRaises(ValueError):
            map_difference([[1536, GRID + 1]], [0], SPANS[0])
        for j in map_difference([[1536, GRID]], [-12, 0, 12], SPANS[0]):
            self.assertAlmostEqual(j.middle(), SPANS[0].middle(), 13)
        with self.assertRaises(ValueError):
            evolving([GRID] * 256, [0])
        with self.assertRaises(ValueError):
            evolving([GRID + 1] * 256, [0])
        self.assertEqual(evolving([], [-1, 0, 1])[0].middle(), 0.0)
        y = evolving([GRID] * 128 + [-GRID] * 128, [-2, 0, 2])
        self.assertEqual(y[0].middle(), y[-1].middle())

    def test_direction(self):
        row = json.loads(
            Path(__file__).with_name("witness.json").read_text(encoding="utf-8")
        )["rigid"]
        for i in (0, 1):
            v = row[0]["direction"]
            v[i] += 1
            with self.assertRaises(ValueError):
                prove("rigid", row)
            v[i] -= 1

    def test_covariance(self):
        p = [ratio(1, 200), ratio(-1, 200)]
        q = action([0, 0], p)
        self.assertAlmostEqual(q[0].middle(), 0.005 * 0.005 * 0.005 * 0.7, 16)
        self.assertAlmostEqual(distance([0, 0], p).middle(), math.sqrt(2 / 0.7), 13)

    def test_camera(self):
        self.assertEqual([pulse(k) for k in (-128, 0, 128)], [0.0, 1.0, 0.0])
        self.assertAlmostEqual(reading(64, 54)[0], 2.0)

        def gap(offset, width):
            return max(abs(a - b) for _, a, b in bins(offset, width))

        self.assertAlmostEqual(gap(0, 54), 0.1432007341, 8)
        self.assertAlmostEqual(gap(32, 54), 0.6870446478, 8)
        self.assertLess(gap(0, 8), 0.004)
        self.assertGreater(gap(32, 8), gap(0, 54))

    def test_grazing(self):
        x, y = grazing(exposure=64)
        value = 0.4 * 0.6**1.5 * (math.tau * 64 / 7200) ** 5 / (1440 * math.pi)
        self.assertLess(x, value)
        self.assertLess(value, y)
        self.assertLess(grazing(power=2)[1], x)
