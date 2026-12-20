"""Numerical, scope and failure controls for the velocity study. Standard library."""

import math
import unittest
from shifts import (
    arc_price,
    certificate,
    depth,
    limits,
    ellipse,
    angular_weight,
    figure,
)
from shifts.common import data


class Shifts(unittest.TestCase):
    def test_small_shifts(self):
        d = certificate.checked_depth()
        self.assertLess(d["no_reference"], 0.041)
        self.assertGreater(d["power"], 0.96)
        self.assertLess(d["small_offsets"], 0.341)
        self.assertGreater(d["calibrated"], 0.9581)

    def test_loose_bound(self):
        self.assertEqual(limits.reflected(0.69, 3.22), 1.0)
        self.assertEqual(limits.power(20.0, 800), 1.0)
        self.assertAlmostEqual(limits.power(0.0, 800), 0.01)
        for bad in (float("inf"), float("nan"), -0.01):
            with self.assertRaises(ValueError):
                limits.power(bad, 800)

    def test_signed_control(self):
        c = depth.prices()
        self.assertLess(c["tv_800"], 0.00000181)
        self.assertLess(c["records"][0]["parents"]["16000"], 0.0431)
        self.assertLess(c["geometry"]["hidden_cap"], 0.1137)

    def test_changing_eligibility(self):
        rows = data("results")["occupancy"]
        self.assertLess(max(certificate.endpoint(rows)) + 0.00142, -0.0011)
        rows["hidden"][0] = 0.199 * rows["eligible"][0]
        with self.assertRaisesRegex(ValueError, "endpoint cap"):
            certificate.endpoint(rows)

    def test_discrete_choices(self):
        table = certificate.calibrated()
        self.assertEqual(table["mixed"][1], 306)
        self.assertEqual(table["solo"][1], 738)
        self.assertGreater(table["solo"][0], 0.8406)
        failures = certificate.failure_results()
        self.assertGreater(failures[0], 0.836)
        self.assertGreater(failures[1], 0.712)

    def test_invalid_summary(self):
        for key in ("center", "gross", "charge"):
            t = data("forecasts")["blend"][0]
            t["bounds"][0][key].pop()
            with self.assertRaises(ValueError):
                certificate.decision(t, data("scores")["blend"])
        t = data("forecasts")["sky"][0]
        t["bounds"][1] = t["bounds"][0]
        with self.assertRaises(ValueError):
            certificate.decision(t, data("scores")["sky"])

    def test_peak(self):
        a, b = figure.model(), figure.model(bias=0.18)
        c = figure.model(twin=False)
        for date in ("first", "last"):
            self.assertAlmostEqual(a[date]["light"], c[date]["light"])
            self.assertAlmostEqual(b[date]["point"] - a[date]["point"], 0.18)
        self.assertAlmostEqual(
            a["last"]["point"] - a["first"]["point"], 2.878972, places=5
        )
        self.assertEqual(figure.verify(), 40)

    def test_cadence(self):
        self.assertAlmostEqual(arc_price.moments()[1], math.pi * 4.19 / 64)
        for h in (5, 6, 9, 12):
            m = arc_price.noise(h, 0.05)
            for p in (40, 43, 50, 71, 80):
                x = math.pi * h / p
                a = math.sin(x) / x
                b = math.sin(3 * x) / (3 * x)
                self.assertLessEqual((0.1 * a + 0.9 * b) / (a - b), m["b"] + 1.0e-12)
        self.assertGreater(
            arc_price.test(9, 0.05, 610)["power"] * arc_price.supply(800, 610), 0.8457
        )
        self.assertLess(arc_price.test(6, 0.05, 610)["power"], 0.8)

    def test_harmonics(self):
        self.assertLess(angular_weight.controls()["m2"], 0.16)
        self.assertEqual(angular_weight.sufficient(9, 0.05)["package"], 2831)
        self.assertEqual(ellipse.price(12, 0.05, 0.10)["geometric"], 2140)
        with self.assertRaises(ValueError):
            ellipse.bands(9, 0.45)
