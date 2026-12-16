"""Independent checks on the signed separation calculation."""

from decimal import Decimal, localcontext
from math import sqrt
import unittest

from passage import best, image, verify, test_price as price, MILLION
import forecast_counts


class Passage(unittest.TestCase):
    def test_decimal(self):
        with localcontext() as c:
            c.prec = 50
            a = Decimal("407.2")
            terms = [(x + (x**2 + 4 * a).sqrt()) / 2 for x in (500, 1000, 1500)]
            x0, y, x1 = terms
            middle = 2 * x0 * x1 / (x0 + x1)
            d = middle - a / middle
            chord = x0 + (x1 - x0) * (d - 500) / 1000
            for ordered in (True, False):
                design = best(0.001, ordered)
                retain = middle / chord
                if not ordered:
                    retain = retain.sqrt()
                self.assertAlmostEqual(float(1 - retain), design.threshold, places=14)
                self.assertAlmostEqual(design.middle, float(d), places=11)
            self.assertAlmostEqual(float((x0 - 2 * y + x1)), 0.270426718, places=8)

    def test_anchors(self):
        no_leak = best(0)
        target = sqrt(image(500) * image(1500))
        self.assertAlmostEqual(no_leak.middle, target - 407.2 / target, places=8)
        self.assertEqual(price(no_leak.delta, 0.08), 33)
        self.assertEqual(price(best(1e-4).delta, 0.08), 178)
        self.assertIsNone(price(best(1e-4, False).delta, 0.08))
        self.assertAlmostEqual(no_leak.delta, best(0, False).delta)
        self.assertAlmostEqual(sum(no_leak.weights), 1.0)
        self.assertAlmostEqual(no_leak.weights[1], 0.5)

    def test_gap(self):
        for ordered in (True, False):
            for limit in (0, 30, 75, 100, 179, 200, 1000):
                for left, right, a in [
                    (500.0, 1500.0, 407.2),
                    (180.0, 810.0, 25.5),
                    (600.0, 1200.0, 1800.0),
                ]:
                    d = best(limit / MILLION, ordered, left, right, a)
                    verify(d, 1000)
                    u = 1 - limit / MILLION
                    for j in range(2001):
                        p = j / 2000
                        s = image(left + (right - left) * p, a)
                        c = image(left, a) * (1 - p) + p * image(right, a)
                        weights = [1 - p, -1.0, p * u] if ordered else [1 - p, -1 / u, p]
                        raw = (
                            (1 - p) * u * image(left, a)
                            + weights[1] * s
                            + (p * u * image(right, a))
                        )
                        candidate = max(0.0, raw / sum(map(abs, weights)))
                        self.assertGreaterEqual(d.delta + 1e-10, candidate)
                        self.assertLessEqual(s, c + 1e-10)

    def test_catalogue(self):
        for xml in [
            b"<!DOCTYPE VOTABLE><VOTABLE/>",
            b"<VOTABLE/>",
            b'<VOTABLE><INFO name="QUERY_STATUS" value="OVERFLOW"/></VOTABLE>',
        ]:
            with self.assertRaises(ValueError):
                forecast_counts.parse(xml)
        for ratio in [0.01, 0.25, 0.809999, 0.95, 1.0]:
            for x in [0.001, 10.0, 1000.0, 1.0e6]:
                original = 2 / (x + sqrt(x * x + 4))
                other = 2 * ratio / (x + sqrt(x * x + 4 * ratio))
                self.assertLessEqual(other / original, sqrt(ratio) + 1e-14)
                self.assertGreaterEqual(other / original, ratio - 1e-14)
                if ratio < 0.81:
                    self.assertLess(other / original, 0.9)

    def test_rival(self):
        for ordered in (True, False):
            d = best(0.002, ordered)
            for i in range(1001):
                s, t, g, v = d.curves(500 + i)
                self.assertAlmostEqual(g * s, v * t, places=10)
            for p in [-1, 1, 2]:
                with self.assertRaises(ValueError):
                    best(p, ordered)
            with self.assertRaises(ValueError):
                d.curves(499.0)


if __name__ == "__main__":
    unittest.main()
