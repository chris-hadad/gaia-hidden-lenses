"""Targeted checks of normalization, bounding, and the edges of the examples."""

import math
from fractions import Fraction
import unittest

import bounds
import clocks
import correction
import figure
import power
import radial
import replacement
import steady


class Reader(unittest.TestCase):
    def test_angular(self):
        self.assertEqual(bounds.angular(2, 0), Fraction(3, 8))
        self.assertEqual(bounds.angular(1, 1), Fraction(1, 8))
        self.assertEqual(bounds.angular(0, 0), 1)

    def test_outward(self):
        x = bounds.exact(Fraction(-2, 7))
        y = bounds.exact(Fraction(3, 8))
        for z, q in (
            (x * y, Fraction(-3, 28)),
            (x / y, Fraction(-16, 21)),
            (-x, Fraction(2, 7)),
        ):
            self.assertTrue(z.a <= q * bounds.SCALE <= z.b)
        with self.assertRaises(ValueError):
            y / x

    def test_j0(self):
        zero = radial.bessel(Fraction(0))
        self.assertTrue(zero.a <= bounds.SCALE <= zero.b)
        self.assertLess(radial.bessel(Fraction(3)).b, 0)
        self.assertGreater(radial.bessel(Fraction(6)).a, 0)
        with self.assertRaises(ValueError):
            radial.bessel(Fraction(10))

    def test_j0_integral(self):
        for argument in (1, 4, 7):
            approx = (
                math.fsum(
                    math.cos(argument * math.cos(math.tau * i / 256))
                    for i in range(256)
                )
                / 256
            )
            self.assertAlmostEqual(
                approx, radial.bessel(Fraction(argument)).a / bounds.SCALE, places=12
            )

    def test_regularization(self):
        self.assertEqual(bounds.exact(-1).sqrt().pair(), [0, 1])
        x = bounds.exact(2).sqrt()
        self.assertLessEqual(x.a * x.a, 2 * bounds.SCALE**2)
        self.assertGreaterEqual(x.b * x.b, 2 * bounds.SCALE**2)

    def test_binomial(self):
        self.assertEqual(replacement.binomial(4, Fraction(1, 2), 3), Fraction(5, 16))
        self.assertGreater(
            replacement.binomial(500, Fraction(".4888"), 270), Fraction(".01")
        )
        self.assertLess(replacement.binomial(500, Fraction(".56"), 272), Fraction(".8"))

    def test_circle_points(self):
        for a, b in replacement.quadrant(128):
            self.assertAlmostEqual(math.hypot(a, b) / replacement.B, 1.0, places=10)
        with self.assertRaises(ValueError):
            replacement.quadrant(31)

    def test_cdf(self):
        for k in (0, 1, 2, 4):
            y = power.phi_at(Fraction(k))
            self.assertAlmostEqual(
                y.a / bounds.SCALE, 0.5 + 0.5 * math.erf(k / math.sqrt(2)), places=12
            )
        with self.assertRaises(ValueError):
            power.phi_at(Fraction(6))

    def test_steady(self):
        d = steady.obstruction()
        self.assertLess(d["uncut_tv"], 0.193)
        for row in d["nested"]:
            p = row["sufficient"]
            self.assertLess(row["tv_bound"], p / (1 - p))

    def test_chord(self):
        self.assertAlmostEqual(clocks.speeds(1)[1], 0.3330092347, places=9)
        self.assertAlmostEqual(clocks.first_record(), 0.20105458805, places=10)
        self.assertAlmostEqual(clocks.enough(3, 0.5, 2), 0.5)

    def test_calibration(self):
        s = figure.clean(1)
        self.assertLess(s, 0.361)
        self.assertLess(s, figure.clean(1.01))
        self.assertGreater(figure.clean(1.15), 0.70)

    def test_mask(self):
        d = correction.verify()
        self.assertGreater(d["retained_above"], 0.18)
        self.assertGreater(correction.single_failure()["rejection_above"], 0.94)

    def test_synthetic_geometry(self):
        self.assertIn("Outside", figure.diagram())
        self.assertIn("Inside", figure.diagram())
        self.assertNotIn("<script", figure.diagram())


if __name__ == "__main__":
    unittest.main()
