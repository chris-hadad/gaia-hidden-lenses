"""Synthetic design and failure controls before access."""

import unittest
import numpy as np
from scipy.linalg import cholesky
from experiment3 import (
    cardinal,
    knots,
    space,
    compressed,
    marginal,
    profile,
    coupling,
    independent_space,
    covariance,
)


class Synthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        g = np.random.default_rng(1863)
        z = cls.z = np.r_[0.01, 0.01, 0.0233, 0.1, 0.85, np.linspace(0.003, 2.4, 191)]
        a = g.normal(size=(len(z), 5))
        a[:2, 0] += 7
        cls.c = (np.eye(len(z)) + a @ a.T * 0.1) * 0.02
        cls.p = np.linalg.inv(cls.c)
        cls.d = g.normal(size=len(z)) * 0.02

    def test_edges(self):
        from experiment3 import decimals, structure

        z = decimals([".1", ".35", ".350001", ".70", ".700001"])
        np.testing.assert_array_equal(coupling(z), [1, 0, -0.5, -0.5, 0])
        z = decimals([*np.linspace(0.01, 0.84, 75), ".8490691"])
        self.assertEqual(structure(z), structure(z[:-1]) + 1)
        # Tiny column is independent. Refuse it when the chosen numerical basis loses it.
        self.assertRaises(ValueError, space, np.diag([1.0, 0.0]), 2)
        self.assertEqual(space(np.diag([1.0, 4.4e-18]), 2).shape, (2, 2))
        self.assertEqual(structure(decimals([".01", ".01", ".011"])), 2)
        self.assertEqual(structure(decimals(["2.27", "2.28", "2.4"])), 1)

    def test_compression(self):
        z, p, c, d = self.z, self.p, self.c, self.d
        np.testing.assert_allclose(cardinal(knots())[:, 1:], np.eye(22), atol=2e-14)
        for k in [np.ones_like(z, bool), z > 0.0233, z > 0.10, z < 0.85]:
            a = marginal(p, k)
            b = c[np.ix_(k, k)]
            np.testing.assert_allclose(a, np.linalg.inv(b), atol=2e-12)
            w = compressed(a, z[k])
            u = independent_space(b, z[k])
            self.assertEqual(w.shape, u.shape)
            np.testing.assert_allclose(w.T @ w, u.T @ u, atol=2e-8)
            factor = cholesky(a)
            v = cardinal(z[k]) @ np.sin(np.arange(23))
            self.assertAlmostEqual(np.linalg.norm(w @ v), np.linalg.norm(factor @ v), 9)
            for e in (0, 0.004, 0.010, np.inf):
                step = (z[k] <= 0.1).astype(float) if np.any(z[k] <= 0.1) else None

                def f(weights, x):
                    return np.linalg.norm(profile(weights, x, e, step)[0])

                self.assertLessEqual(f(w, d[k]), f(factor, d[k]) + 1e-10)
                self.assertAlmostEqual(f(w, d[k] + 100), f(w, d[k]), 9)
                self.assertAlmostEqual(f(factor, d[k] + 100), f(factor, d[k]), 9)
            if not k.all():
                self.assertGreater(np.linalg.norm(a - p[np.ix_(k, k)]), 0.1)
        self.assertTrue(np.array_equal(cardinal(z)[:1], cardinal(z)[1:2]))

    def test_repeat(self):
        z, p, c, d = self.z, self.p, self.c, self.d
        np.testing.assert_allclose(covariance(p), c, atol=1e-12)
        v = np.sin(z)
        s = np.argsort(z)
        self.assertAlmostEqual(v @ p @ v, v[s] @ p[np.ix_(s, s)] @ v[s], 9)
        self.assertGreater(abs(v @ p @ v - v[s] @ p @ v[s]), 0.01)
        self.assertGreater(abs(v @ p @ v - np.sum(v * v / np.diag(c))), 0.01)
        self.assertRaises(ValueError, space, np.diag([1, 1e-10]))
        self.assertRaises(np.linalg.LinAlgError, covariance, -np.eye(4))
        self.assertRaises(ValueError, profile, p, d, np.inf, np.zeros_like(z))

    def test_cross(self):
        z, c, d = self.z, self.c, self.d
        v = coupling(z)
        self.assertAlmostEqual(v.sum(), 0)
        for rho in (-0.8, -0.2, 0.2, 0.8):
            cross = rho * c @ v / np.sqrt(v @ c @ v)
            matrix = np.block([[np.ones((1, 1)), cross[None, :]], [cross[:, None], c]])
            a = np.r_[0.3, d]
            p = np.linalg.inv(matrix)
            t = np.r_[0, np.ones(len(d))]
            w = np.linalg.solve(c, d)
            r = a[0] - rho * v @ d / np.sqrt(v @ c @ v)
            self.assertAlmostEqual(a @ p @ a, d @ w + r * r / (1 - rho**2), 10)
            self.assertAlmostEqual(t @ p @ a, w.sum(), 9)
            self.assertAlmostEqual(t @ p @ t, np.linalg.inv(c).sum(), 8)
        self.assertRaises(ValueError, coupling, z[z > 0.1])

    def test_cost_of_step(self):
        # The optimal displacement can be shared equally by target and rival.
        d = np.array([0.03, 0.0])
        v, change = profile(np.eye(2), d, 0.004, np.array([1, 0]))
        self.assertAlmostEqual(change, -0.008)
        self.assertAlmostEqual(v @ v, 0.022**2 / 2)
        self.assertAlmostEqual(
            np.linalg.norm(profile(np.eye(2), d, np.inf, np.array([1, 0]))[0]), 0
        )
