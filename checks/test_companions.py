"""Checks of the numerical claims and fail-closed cases for the second study."""

import math
import unittest
from companions import evidence, anchor


class CompanionTest(unittest.TestCase):
    def test_main(self):
        q = evidence.check()
        self.assertLess(q["ceiling"], 0.8)
        self.assertGreater(q["independent"][1], 0.8)
        self.assertGreater(q["corrected"]["including_loss"], 0.8)

    def test_caps(self):
        choice = evidence.data("choices")
        c = evidence.data("results")["occupancy"]
        choice["hidden"][0][6][1] = 50001
        with self.assertRaises(ValueError):
            evidence.parents(choice, c)
        c["hidden"][1] = 0.2 * c["eligible"][1]
        with self.assertRaises(ValueError):
            evidence.parents(evidence.data("choices"), c)
        c = evidence.data("results")["occupancy"]
        c["hidden_reported"][0] = c["hidden"][0]
        with self.assertRaises(ValueError):
            evidence.parents(evidence.data("choices"), c)

    def test_omitted_overflow(self):
        runs = evidence.data("results")["stages"]
        with self.assertRaises(ValueError):
            evidence.distance(runs[:-1])
        baseline = evidence.distance(runs)
        runs[2]["log_sum"] = None
        self.assertGreater(evidence.distance(runs), baseline)

    def test_decreasing_coverage(self):
        nodes = evidence.reference(
            evidence.data("choices"), evidence.data("results")["reference"]
        )
        a = anchor.price(160, 450, 152, nodes)
        b = anchor.price(160, 450, 152, nodes, completion=0.74)
        self.assertLess(b["including_loss"], 0.1)
        self.assertLess(b["availability"], a["availability"])
        self.assertEqual(a["conditional"], b["conditional"])
        with self.assertRaises(ValueError):
            anchor.reference_error(160, 450, 152, nodes[0][:-1], 0)

    def test_binomial(self):
        for k in range(12):
            for p in (0.01, 0.3, 0.5, 0.95):
                self.assertAlmostEqual(
                    anchor.tail(10, k, p),
                    sum(
                        math.comb(10, i) * p**i * (1 - p) ** (10 - i)
                        for i in range(k, 11)
                    ),
                )
        self.assertAlmostEqual(anchor.ceiling(0.0, 800), 0.01)
        self.assertEqual(anchor.ceiling(0.1, 800), 1.0)

    def test_reference(self):
        for d in (1.0, 1.15):
            self.assertLess(anchor.moment_upper(d), 0.043)
            a = [anchor.pilot_limit(160, k * 0.0025, d) for k in range(33)]
            self.assertEqual(a[0], 1.0)
            self.assertEqual(a, sorted(a, reverse=True))
        self.assertGreater(anchor.moment_upper(1.15), anchor.moment_upper(1.0))
