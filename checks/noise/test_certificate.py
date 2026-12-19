"""Positive, adversarial, and rank-free checks on entirely fabricated covariance matrices."""

import unittest

import shared  # noqa: F401
import numpy as np
from certificate import contrast_bound, feasible, response, mat_bound, vectors, features
from comparison import adverse_control, classify
from test_blocks import invented


class Dual(unittest.TestCase):
    def test_cancellation(self):
        from comparison import covariance_allowance

        original = np.eye(5)
        comfortable = original.copy()
        comfortable[0, 0] = 0.6
        ok = covariance_allowance(original, comfortable)
        self.assertAlmostEqual(ok["max_ratio"], 1 / 0.6)
        self.assertLess(0.9999 * (0.05 + ok["tv"]), 0.05)
        for x in (0.0, 1e-8, 0.001):
            bad = np.eye(5)
            bad[0, 0] = x
            # Positive cases still have identity for a standardized covariance.
            self.assertRaises(ValueError, covariance_allowance, original, bad)

    def test_rank_room(self):
        from comparison import orientation_room

        for n in (3, 7, 8):
            record = dict(dimension=12, modular_lower=n, second_lower=11)
            self.assertEqual(orientation_room(record), n >= 8)
            record["second_lower"] = 7
            self.assertFalse(orientation_room(record))

    def test_aggregate(self):
        from verify_values import agreement

        a = {"one": [2, 3.0, True], "last": None}
        agreement(a, a)
        for b in [
            {"one": a["one"]},
            dict(a, one=[2, 3.0, 1]),
            dict(a, one=[2, 4.0, True]),
            dict(a, one=[2, np.nan, True]),
            dict(a, last="missing"),
        ]:
            self.assertRaises(ValueError, agreement, b, a)

    def test_equality(self):
        # Every contrast sees common variance. Uniform replication gives zero
        # residual in the dual. Equal redshifts are irrelevant to this construction.
        n = 20
        w = np.tile(np.eye(2), (n // 2, 1))
        x = 0.1 * w
        g = x @ x.T
        keys = np.arange(n)
        d = np.eye(n) * 0.03
        c = d + g
        y, _ = vectors(features(keys, x, w))
        t, p, b = mat_bound(c, keys, w, y)
        np.testing.assert_allclose(b, w.T @ g @ w, atol=1e-12)
        np.testing.assert_allclose(p, w.T @ d @ w, atol=1e-12)
        damaged = y.copy()
        damaged[0] *= 0.99
        self.assertRaises(ValueError, mat_bound, c, keys, w, damaged)
        # Residual in the wrong class. Ignoring a nonlocal statistical
        # component could attribute all of this common variance to calibration.
        original = g.copy()
        for frac in (0.0, 0.4, 1.0):
            local = d + frac * original
            remaining = (1 - frac) * original
            np.testing.assert_allclose(c, local + remaining)
            np.testing.assert_allclose(w.T @ remaining @ w, (1 - frac) * b, atol=1e-12)

    def test_approximate(self):
        keys, d, x, c = invented(140, 6)
        n = len(c)
        rng = np.random.default_rng(7)
        w = rng.normal(size=(n, 3))
        p = np.linalg.inv(c)
        for model in (x, x[:, :1], x * 0, rng.normal(size=(n, 10))):
            info, b, sd = contrast_bound(c, p, keys, w, model)
            true = (w.T @ x) @ (x.T @ w)
            self.assertGreater(
                np.min(np.linalg.eigvalsh(true - b * np.outer(sd, sd))), 0
            )
            self.assertLess(info["independent_error"], 1e-10)

    def test_adversary(self):
        keys, d, x, c = invented(190, 7)
        p = np.linalg.inv(c)
        q = np.random.default_rng(1).normal(size=(len(c), 4))
        w = x[:, :3] * 100
        info, b, sd = contrast_bound(c, p, keys, w, x)
        v = response(b, 0)
        self.assertTrue(feasible(b, v))
        self.assertFalse(feasible(b, 2 * v))
        self.assertFalse(feasible(b, np.ones(4)))
        wrong = b.copy()
        wrong[0, 1] += 0.01
        self.assertFalse(feasible(wrong, v))
        self.assertRaises(ValueError, response, -b, 0)
        res = adverse_control(c, p, d - 0.00001 * np.eye(len(c)), w, q, sd * v, 0.6)
        self.assertLess(res["inactive_error"], 1e-8)
        self.assertLess(res["active"]["error"], 1e-9)
        self.assertRaises(ValueError, classify, {}, (), [], v, 2.0)

    def test_monitor(self):
        # Repeating the same noisy reading provides no second innovation.
        for t in (0.01, 0.4, 0.9):
            r = np.sqrt(t)
            a = np.full(2, r)
            value = a @ np.linalg.pinv(np.ones((2, 2))) @ a
            self.assertAlmostEqual(value, t)
            self.assertAlmostEqual(
                a @ np.linalg.solve(np.array([[1, t], [t, 1]]), a), 2 * t / (1 + t)
            )
            self.assertGreater(a @ a, value)
        # With the same scalar marginal, rotation can move all information away.
        w = np.diag([2.0, 1.0])
        q = np.eye(2)
        for a in (q, q[:, ::-1]):
            np.testing.assert_allclose(w @ a @ a.T @ w.T, w @ w.T)
        self.assertEqual((w @ q)[0, 0], 2.0)
        self.assertEqual((w @ q[:, ::-1])[0, 0], 0.0)


if __name__ == "__main__":
    unittest.main()
