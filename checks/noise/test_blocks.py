"""Fabricated precision and repeated groups only."""

import unittest

import shared  # noqa: F401
import numpy as np

from algebra import covariance
from blocks import (
    predict,
    blind,
    folds,
    indices,
    ANCHORS,
    sample,
    choose,
    completion,
    inverse_frame,
    binary_rank,
    disjoint,
)
from model import both, certify_rank, examine, shape, woodbury
from predict import stress


def invented(n=100, r=4, seed=831):
    rng = np.random.default_rng(seed)
    keys = np.repeat(np.arange(n), 1 + (np.arange(n) % 5 == 0))
    z = rng.normal(size=(len(keys), r)) * 0.009
    d = np.eye(len(keys)) * 0.014 + 0.002 * (keys[:, None] == keys[None, :])
    return keys, d, z, d + z @ z.T


class Cases(unittest.TestCase):
    def setUp(self):
        self.ids, self.d, self.x, self.c = invented()
        self.p = covariance(self.c)

    def forecasts(self, c):
        fold = folds(self.ids)
        return blind(
            [sample(c, self.ids, fold, spec) for spec in ANCHORS],
            (2, 6),
            4,
            (1, 2, 3, 4, 5),
        )

    def test_blind(self):
        before = self.forecasts(self.c)
        self.assertEqual(before[0], 4)
        fold = folds(self.ids)
        # Any change including NaN, in *both* orientations, must disappear.
        poisoned = self.c.copy()
        both = indices(fold, [0, 1])
        poisoned[np.ix_(both, both)] = np.nan
        after = self.forecasts(poisoned)
        self.assertEqual(before[1], after[1])
        for a, b in zip(before[2], after[2], strict=True):
            self.assertEqual(a[2], b[2])
            for j in range(2):
                self.assertEqual(a[j].keys(), b[j].keys())
                for name in a[j]:
                    np.testing.assert_array_equal(a[j][name], b[j][name])
        clean = predict(self.c, self.ids, (2, 6), 4, (1, 2, 3, 4, 5))
        self.assertTrue(clean["passed"])
        self.assertGreater(clean["frames"][-1]["errors"]["3"]["relative"], 0.01)
        # A genuine nonlocal component missing from both anchors defeats prediction.
        column = 0.012 * (fold < 2)
        bad = predict(
            self.c + np.outer(column, column), self.ids, (2, 6), 4, (1, 2, 3, 4, 5)
        )
        self.assertFalse(bad["passed"])
        self.assertEqual(bad["selection"], clean["selection"])

    def test_empty_support(self):
        hold = folds(self.ids) < 2
        x = self.x.copy()
        x[hold] = 0
        base = self.d + x @ x.T
        for size in (0.0, 0.01):
            c = base + size * np.outer(hold, hold)
            rec = predict(c, self.ids, (2, 6), 4, (1, 2, 3, 4, 5))
            self.assertFalse(rec["passed"])
            self.assertEqual(rec["rank"], 4)
            for item in rec["frames"]:
                values = item["errors"]["4"]
                self.assertAlmostEqual(values["rms"], size)
                self.assertEqual(values["relative"], 1.0 if size else None)
                self.assertIsNone(item["spread"]["opposite"]["relative"])

    def test_group_integrity(self):
        k = self.ids
        fold = folds(k)
        self.assertEqual(len(set(fold)), 10)
        for idx in shape(k):
            self.assertEqual(len(set(fold[idx])), 1)
        self.assertRaises(ValueError, disjoint, k, [0], [1])
        self.assertRaises(ValueError, disjoint, k, [0, 1], [1, 0])
        # Redshift equality between different candidates and a repeat erroneously split.
        self.assertNotEqual(len(set(k)), len(set(k // 2)))
        self.assertGreater(len(folds(np.arange(len(k)))), len(set(k)))

    def test_reconstruct(self):
        rep = shape(self.ids)
        for sign, m, other in [(1, self.c, self.p), (-1, self.p, self.c)]:
            rec, v, d, t = examine(m, other, self.ids, 4, sign)
            self.assertLess(rec["relative_off"], 1e-10)
            self.assertGreater(rec["wrong_sign"]["relative"], 0.05)
            self.assertGreater(rec["diagonal_only"]["relative"], 0.01)
            np.testing.assert_allclose(m, d + sign * v @ v.T, atol=1e-10)
            np.testing.assert_allclose(t, other, atol=1e-10)
        alt, _ = woodbury(-self.d, self.x, 1, rep)
        self.assertIsNone(alt)
        self.assertIsNone(woodbury(self.d, 30 * self.x, -1, rep)[0])
        self.assertRaises(ValueError, woodbury, self.d, self.x, 0, rep)
        self.assertEqual(certify_rank(self.p, self.ids, 10)["modular_lower"], 10)
        self.assertEqual(binary_rank(np.ones((5, 5))), 1)
        self.assertEqual(binary_rank(np.diag([1.0, 2.0**-90, 0.0])), 2)
        self.assertEqual(binary_rank(np.zeros((2, 4))), 0)

    def test_singular(self):
        # Structural uniqueness is lost when a column vanishes off one key.
        t = np.zeros(len(self.ids))
        t[self.ids == 0] = 0.01
        g = self.x @ self.x.T + np.outer(t, t)
        d = self.d - np.outer(t, t)
        self.assertGreater(np.linalg.eigvalsh(d)[0], 0)
        np.testing.assert_allclose(d + g, self.c, atol=1e-14)
        self.assertGreater(t @ g @ t, t @ (self.c - self.d) @ t)
        r, _ = choose(np.array([2.0, 1.0, 0.25, 1e-16, 1e-17]), (2, 4), 3)
        self.assertEqual(r, 3)
        m = np.diag([1.0, 1e-14])
        self.assertRaises(ValueError, completion, inverse_frame(m), m, m, 2)
        weak = np.array([1.0, 0.01, 1e-7])
        a = np.diag(weak)
        b = np.diag(weak**0.5)
        np.testing.assert_allclose(
            completion(inverse_frame(a), b, b, 3), np.eye(3), atol=1e-10
        )
        a[2, 2] *= 0.01
        self.assertGreater(completion(inverse_frame(a), b, b, 3)[2, 2], 99.0)

    def test_stress(self):
        s = stress(self.p, self.c, self.ids, 4)
        self.assertLess(s["pivoted"]["drift"]["relative"], 1e-10)
        self.assertGreater(
            s["0.99"]["drift"]["relative"], s["0.01"]["drift"]["relative"]
        )
        self.assertEqual(s["0.5"]["held_change"]["relative"], 0.0)

    def test_larger(self):
        keys, d, x, c = invented(n=500, r=40)
        p = covariance(c)
        r = predict(c, keys)
        self.assertTrue(r["passed"])
        report, g, base, t, u = both(c, p, keys, r["rank"])
        np.testing.assert_allclose(base, d, atol=1e-10)
        for k in ("covariance", "precision"):
            self.assertLess(report[k]["relative_off"], 1e-9)
        self.assertLess(report["cross_product"], 1e-8)
        self.assertGreater(report["exact"]["modular_lower"], 128)
        np.testing.assert_allclose(g @ g.T, x @ x.T, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
