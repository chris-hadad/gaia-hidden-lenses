"""Only fabricated covariance and angles. No evaluation of actual profiles."""

import unittest
import numpy as np
from early import covariance, limits, interval, intersection, uniform_margin


class Synthetic(unittest.TestCase):
    def test_order(self):
        p = np.array([["7", "1", "-2"], ["1", "6", "3"], ["-2", "3", "10"]])
        q = p[::-1, ::-1].copy()
        S, v, d = covariance(p, q)
        np.testing.assert_allclose(v, np.linalg.solve(S[:2, :2], S[:2, 2]))
        self.assertAlmostEqual(d * np.linalg.inv(S)[2, 2], 1.0)
        x = np.array([1.0, 2.0, 3.0])
        self.assertAlmostEqual(
            (x @ np.linalg.solve(S, x))
            / (x[:2] @ np.linalg.solve(S[:2, :2], x[:2]) + (x[2] - v @ x[:2]) ** 2 / d),
            1.0,
        )
        for bad in [p, p[::-1], q[[1, 0, 2]][:, [1, 0, 2]], q[:2], -q.astype(float)]:
            self.assertRaises(ValueError, covariance, p, bad)
        for bad in [np.diag([1, 0, 2]), np.ones((3, 3)), np.diag([1, 1, -1])]:
            self.assertRaises(ValueError, covariance, bad, bad[::-1, ::-1])

    def test_sign(self):
        for p, e, s in [(1, 1, "up"), (1, 1, "down"), (2, 1, "down"), (0.5, 1, "up")]:
            self.assertEqual(limits(p, e, s), tuple(sorted((p, e))))
        self.assertEqual(limits(3.0, 1.0, "local"), (0.0, np.inf))
        for bad in (
            (1, 2, "down"),
            (2, 1, "up"),
            (0, 1, "up"),
            (1, 0, "local"),
            (1, 3, "local"),
            (1, 1, ""),
            (np.inf, 1, "down"),
        ):
            self.assertRaises(ValueError, limits, *bad)
        np.testing.assert_allclose(interval(1, 3, 1, 1, 0.03), [0.6, 1.0])
        self.assertRaises(ValueError, interval, 2, 1, 1, 1, 1)

    def test_shared_target(self):
        y = [[1, 5], [1, 2], [4, 5]]
        d = [0, 0, 0]
        self.assertTrue(all(intersection([y[0], t], [0, 0])[0] <= t[1] for t in y[1:]))
        left, right = intersection(y, d)
        self.assertGreater(left, right)
        self.assertRaises(ValueError, uniform_margin, y, d, np.eye(2))
        self.assertRaises(ValueError, intersection, y, [1, 1, 1])
        self.assertRaises(ValueError, intersection, [[1, 0], [1, 2]], [0, 0])
        # Here the bottleneck joins two different rivals.
        x = [[-10, 10], [-1, 2], [2, 5]]
        v = [0, 1, 2]
        self.assertEqual(intersection(x, v).tolist(), [0, 1])
        self.assertAlmostEqual(uniform_margin(x, v, np.eye(2)), 1 / np.sqrt(2))
        # Both late shifts identical but their density regressions are different.
        self.assertEqual(uniform_margin(x, v, np.ones((2, 2))), 10.0)
        self.assertTrue(np.isposinf(uniform_margin(x, v, np.zeros((2, 2)))))
        self.assertAlmostEqual(uniform_margin(x, v, [[1, -2], [-2, 4]]), 1 / 3)
        self.assertRaises(
            ValueError, uniform_margin, x, v, [[1, 1], [1, 0.999999999999]]
        )
        self.assertRaises(ValueError, uniform_margin, y, d, np.ones((2, 2)))
        for fac in (0.99, 1.01):
            a, b = intersection(x, [0, 1 + fac / 2, 2 - fac / 2])
            self.assertEqual(a <= b, fac < 1)
