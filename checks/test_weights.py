"""Offline invariants of the calculation from aggregate integrations."""

from copy import deepcopy
from math import exp, isclose, log
import unittest
from weights import (
    GRID,
    MASS,
    NAMES,
    POPULATIONS,
    PROB,
    all_cases,
    crossing,
    distortion,
    healthy,
    illustration,
    missed_increase,
    odds,
    population,
    quantile,
    read,
    solve,
    summary,
)


class Weights(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read()
        cls.results = all_cases()

    def test_switch(self):
        self.assertIsNone(crossing(0.04, 100))
        self.assertEqual(crossing(-0.05, 0.5), 1.0)
        for gap in [-0.65, -0.3, 0.4, 0.08]:
            for ratio in [0.05, 1, 20]:
                self.assertAlmostEqual(
                    odds(crossing(gap, ratio), ratio) * abs(gap), 0.05, 11
                )
        for p, r in [(-1, 0.5), (1.01, 2), (0.5, 0)]:
            with self.assertRaises(ValueError):
                odds(p, r)

    def test_curve(self):
        self.assertEqual(len(self.results), 8)
        for v in self.results.values():
            if not v["annual_check"]:
                self.assertIsNone(v["interval"])
                self.assertIsNone(v["curve"])
                continue
            self.assertEqual([x[0] for x in v["curve"]], list(GRID))
            self.assertEqual(v["curve"][0][1], 0)
            gap = v["binary"] - v["single"]
            self.assertAlmostEqual(v["curve"][-1][1], gap)
            for p, z, a, b, decision in v["curve"]:
                self.assertTrue(a <= z + 1.0e-10 and z <= b + 1.0e-10)
                self.assertAlmostEqual(z, odds(p, v["ratio"]) * gap, 10)
                if decision != "unresolved":
                    self.assertTrue(v["diagnostics"])
                    self.assertLessEqual(max(z - a, b - z), 0.01)
                if decision == "below":
                    self.assertLess(max(abs(a), abs(b)), 0.05)

        case = dict(single=0.2, binary=0.3, ratio=1.0)
        self.assertAlmostEqual(missed_increase(case, 0.1), 0.04 / 0.79)
        with self.assertRaises(ValueError):
            missed_increase(dict(case, single=0.85, binary=0.85), 0.9)

    def test_change_of_scale(self):
        adjusted = deepcopy(self.rows)
        for k, blocks in adjusted.items():
            for pair in blocks:
                for row in pair:
                    for f in ("single", "binary", "window"):
                        for suffix in ("", "_below", "_outside"):
                            row[f + suffix] *= 7.234
        for key, v in self.results.items():
            alt = solve(adjusted, *key.split("/"))
            self.assertAlmostEqual(alt["ratio"], v["ratio"], 11)
            self.assertAlmostEqual(alt["binary"], v["binary"], 11)
            self.assertEqual(alt["diagnostics"], v["diagnostics"])

    def test_window_case(self):
        self.assertAlmostEqual(PROB, 0.01176792215, 10)
        for prior in NAMES:
            for method in ("net", "particle"):
                a = self.rows[prior, method, "annual"]
                z = population([r for pair in a for r in pair])
                for field in ("", "_below", "_outside"):
                    self.assertAlmostEqual(z["window" + field], z["binary" + field], 10)

    def test_influence(self):
        b = deepcopy(self.rows["physical", "net", "range"])
        b[0][0]["ess_single"] = 0.0
        self.assertFalse(healthy(b))
        self.assertFalse(healthy([b[1]]))

    def test_probability_order(self):
        # Summation over branches must precede taking each ratio.
        for prior in NAMES:
            for scenario in POPULATIONS:
                for target in MASS:
                    key = "/".join((prior, target, scenario))
                    block = self.rows[prior, "net", scenario]
                    v = summary(block, target, scenario == "annual")[0]
                    d = self.results[key]
                    self.assertAlmostEqual(exp(v[0]), d["ratio"])
                    self.assertTrue(0 <= d["single"] <= 1 and 0 <= d["binary"] <= 1)

    def test_heavy_tails(self):
        for df, q in [(15, 2.131449546), (31, 2.039513446), (47, 2.011740514)]:
            self.assertTrue(isclose(quantile(df), q, abs_tol=2.0e-8))
        self.assertAlmostEqual(log(odds(0.5, 1.0)), log(0.5))

    def test_three_states(self):
        illustration()
        a, b = distortion(self.results["physical/outside/range"])
        self.assertTrue(69.8 < a < b < 69.9)
        with self.assertRaises(ValueError):
            distortion(dict(single=0.96, binary=0.99, ratio=1.0))


if __name__ == "__main__":
    unittest.main()
