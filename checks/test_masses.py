"""Reconstruct the example and challenge its physical assumptions."""

from math import hypot, pi, sin, cos, sqrt
import unittest

from two_masses import (
    TIMES,
    A,
    construct,
    observe,
    add,
    scaled,
    radius,
    companion,
    contrast,
    flux_range,
    plane,
    shift,
)
from seasons import project


class Companions(unittest.TestCase):
    def test_equal_positions(self):
        for k in range(40, 81):
            r = k / 80.0
            m = construct(r)
            for t in TIMES:
                high, low, u, v = observe(t, m, r)
                self.assertLess(hypot(u[0] - v[0], u[1] - v[1]), 1.0e-10)
                for x, y, a in [(high, u, A), (low, v, A * r)]:
                    self.assertGreater(hypot(*x), 150.0)
                    self.assertAlmostEqual(hypot(*y) - a / hypot(*y), hypot(*x), places=10)
                    self.assertAlmostEqual(x[0] * y[1] - x[1] * y[0], 0.0, delta=2.0e-10)
        with self.assertRaises(ValueError):
            construct(0.49)

    def test_radii(self):
        m = construct()
        for h, period, want in [(m[2], 3.0, 0.188140602), (m[3], 1.5, 0.151956284)]:
            values = [
                hypot(*add(scaled(cos(i * pi / 2048), h[0]), scaled(sin(i * pi / 2048), h[1])))
                for i in range(2048)
            ]
            self.assertAlmostEqual(max(values), radius(h), delta=1.0e-6)
            self.assertAlmostEqual(radius(h), want, places=8)
            self.assertLess(companion(radius(h), period), 0.024)

    def test_contraction(self):
        heavy = sqrt(2) + 4 / sqrt(3)
        light = sqrt(2) + 4
        self.assertLess(heavy * 0.5 * A / 157.0, 3.0)
        self.assertLess(heavy * 0.5 * A / 157**2, 0.015)
        self.assertLess(light * 0.5 * A / 157.0, 3.38)
        self.assertGreater(5 * (3 / 2) ** (2 / 3), 3.38)
        self.assertGreater(5 * (1.5 / 2) ** (2 / 3), 3.0)

    def test_small_parallax(self):
        rows = [
            [1.0, 0.0, t, 0.0] if k == 0 else [0.0, 1.0, 0.0, t] for t in TIMES for k in range(2)
        ]
        y = [component for t in TIMES for component in shift(plane(t), A)]
        far = 0.01 * (12 / 2) ** (2 / 3)
        self.assertGreater(0.5 * hypot(*project(rows, y)), 0.43)
        self.assertLess((2 + 0.5 * A / 150**2) * sqrt(6) * far, 0.17)

    def test_between(self):
        m = construct()
        self.assertAlmostEqual(contrast(m)[1], 0.706847391, places=8)
        high, low = observe(TIMES[2] + 60 / 365.25, m)[2:]
        self.assertAlmostEqual(hypot(*add(high, scaled(-1, low))), 0.093304, places=6)
        self.assertAlmostEqual(flux_range(m) * 1.0e6, 6.3083, places=4)

    def test_free_light(self):
        m = construct()
        ratio = []
        for t in TIMES:
            high, low, u, v = observe(t, m)

            def plus(x, y):
                return hypot(*y) ** 2 / (hypot(*x) * (2 * hypot(*y) - hypot(*x)))

            ratio.append(plus(high, u) / plus(low, v))
        mid = sqrt(min(ratio) * max(ratio))
        change = [(v - mid) / (v + mid) for v in ratio]
        self.assertAlmostEqual(max(map(abs, change)), flux_range(m), places=11)
        for sign, r in zip(change, ratio, strict=True):
            self.assertAlmostEqual((1 - sign) * r, (1 + sign) * mid, places=13)


if __name__ == "__main__":
    unittest.main()
