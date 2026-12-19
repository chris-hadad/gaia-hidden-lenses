"""Synthetic challenges to the additional variance, precision, and response results."""

import unittest

import shared  # noqa: F401
import numpy as np
from scipy.special import ndtr

from algebra import covariance, Residual, basis
import diagnostic
import hull
import independent_bound
import joint_gain
import minimum
import obstruction
import price
import specific
import tolerance
from test_blocks import invented


class Results(unittest.TestCase):
    def test_rank_limit(self):
        a = np.diag([8.0, 5.0, 3.0, 1.0])
        r = obstruction.bounds(a, (1, 2, 3))
        self.assertAlmostEqual(r["ranks"]["2"]["tail"], np.sqrt(10))
        self.assertLess(r["ranks"]["3"]["operator_floor"], 1.0)
        self.assertGreater(r["ranks"]["1"]["operator_floor"], 4.99)
        self.assertRaises(ValueError, obstruction.bounds, np.zeros((4, 4)))

    def test_hessian(self):
        keys = np.array([2, 0, 1, 0, 1, 2, 0, 2, 0, 3])
        b = minimum.Blocks(keys)
        rng = np.random.default_rng(78)
        x = rng.normal(size=(10, 10))
        g = x @ x.T + np.eye(10)
        r = b.hess(g)
        step = rng.normal(size=len(r))
        u = b.unpack(step)
        np.testing.assert_allclose(r @ step, b.grad(g @ u @ g), atol=1e-10)
        self.assertGreater(np.linalg.eigvalsh(r)[0], 0.0)
        base = np.eye(10) + 0.001 * u
        cost, inv = b.local(base)
        self.assertAlmostEqual(cost, np.log(np.linalg.det(base)))
        np.testing.assert_allclose(base @ inv, np.eye(10), atol=1e-12)

    def test_optimum(self):
        # For equal loadings and equal weights the sum direction is farthest
        # from the local law. Symmetrization forces one common local variance.
        n = 16
        c = 0.05 * np.eye(n) + 0.005 * np.ones((n, n))
        p = covariance(c)
        q = np.ones(n)
        ids = np.arange(n)
        v = q / np.sqrt(q @ c @ q)
        true = 0.005 * n / (0.05 + 0.005 * n)
        d, z, _ = minimum.propose(
            c, v, ids, [0.02, 0.002, 0.0002, 0.00002, 0.000002, 0.0000002]
        )
        for rec in (
            minimum.certify(c, v, ids, d, z),
            independent_bound.check(p, c, v, ids, d, z),
        ):
            self.assertLessEqual(rec["lower"], true)
            self.assertGreaterEqual(rec["upper"], true)
            self.assertLess(rec["upper"] - rec["lower"], 0.001)
        self.assertRaises(
            ValueError,
            independent_bound.check,
            p,
            c,
            v,
            ids,
            d + 0.0001 * np.ones_like(d),
            z,
        )
        self.assertRaises(ValueError, independent_bound.check, p, c, v, ids, -d, z)
        self.assertRaises(ValueError, minimum.certify, c, v, ids, d, 100 * z)
        self.assertFalse(independent_bound.positive(np.ones((2, 2))))
        self.assertTrue(independent_bound.positive(np.diag([1.0, 1e-20])))

    def test_short_blocks(self):
        keys, d, x, c = invented(60, r=7)
        a = minimum.solve(c, keys, x[:, 1], covariance(c))
        f = (x[:, 1] @ x) @ (x.T @ x[:, 1]) / (x[:, 1] @ c @ x[:, 1])
        for k in ("independent", "certificate"):
            self.assertGreaterEqual(f, a[k]["lower"])
            self.assertLess(a[k]["upper"] - a[k]["lower"], 0.0005)

    def test_offset_refit(self):
        rng = np.random.default_rng(708)
        keys, d, x, c = invented(20)
        p = covariance(c)
        u = basis(keys % 3)
        y = rng.normal(size=(len(c), 2))
        a = 0.01 * rng.normal(size=len(c))
        t = 0.9
        r = Residual(p, u)
        b = y.T @ r.apply(a)[0]
        k = price.precision(p, a, t)
        np.testing.assert_allclose(
            k @ (c - t * np.outer(a, a)), np.eye(len(c)), atol=1e-11
        )
        true = Residual(k, u).gram(y)
        np.testing.assert_allclose(
            true, r.gram(y) + t * np.outer(b, b) / (1 - t * r.gram(a)), atol=1e-10
        )
        self.assertGreater(
            abs(true - r.gram(y) - t * np.outer(b, b) / (1 - t * (a @ p @ a))).max(),
            1e-4,
        )
        # An offset-only noise measurement has no effect on separation.
        pp = price.precision(p, 0.001 * u[:, 1], t)
        np.testing.assert_allclose(Residual(pp, u).gram(y), r.gram(y), atol=1e-10)
        self.assertRaises(ValueError, price.precision, p, 30 * a, t)

    def test_redshift_frames(self):
        z = np.array([0.01, 0.015, 0.4, 0.9, 1.8])
        h = z + 0.0008
        a, b, c, d = specific.derivative(z, h).T
        self.assertGreater(min(a - c), 0.0)
        np.testing.assert_allclose(
            b - a, 0.0005 / (np.sqrt(6) * np.log(10) * (1 + h)), atol=1e-14
        )
        np.testing.assert_allclose(
            d - c, 5 * np.log10(1 + 0.0001 / (1 + h)) / np.sqrt(6), atol=1e-14
        )

    def test_response_error(self):
        rows = np.eye(5)[[0, 4]]
        rows[0, 4] = -0.4
        rows[1, 0] = -0.1
        h = np.array([0.1, 0, 0, 0, 0.45])
        move = tolerance.linear_shift(rows, h)
        self.assertLess((rows @ h)[0], 0)
        for ratio in (0.0, 0.5, 1.0, 2.0):
            f = rows[0] + ratio * rows[1]
            self.assertGreaterEqual(f @ move + 1e-12, abs(f @ h))
        self.assertGreater(tolerance.price(0.81, 0.2, 0.24, 0.01, 0.005)["lower"], 0.8)
        self.assertRaises(ValueError, tolerance.price, 0.81, 0.99, 0.24, 0.01, 0.02)
        self.assertRaises(ValueError, tolerance.linear_shift, np.zeros_like(rows), h)

    def test_convex_response(self):
        a = np.eye(5)
        b = np.diag([1.0002, 0.9997, 1.0, 1.0, 1.0])
        v = hull.variation([a, b])
        for w in np.linspace(0.0, 1.0, 31):
            for z in (-2.0, -1.0, 1.0, 3.0):
                mixed = w * ndtr(z) + (1 - w) * ndtr(z / np.sqrt(b[1, 1]))
                inner = ndtr(z / np.sqrt(w + (1 - w) * b[1, 1]))
                self.assertLess(abs(inner - mixed), v["allowance"])
        self.assertRaises(ValueError, hull.variation, [a, 1.5 * b])
        means = np.array([[0.1, 0.2], [1.0, 1.5]])
        prob = diagnostic.wedges(means, np.eye(2), 1.0, np.zeros(2))
        np.testing.assert_allclose(prob, np.prod(ndtr(means), axis=1), atol=1e-12)

    def test_no_neighbor(self):
        faces = np.zeros((600, 5))
        faces[:, 0] = 1.0
        c = np.eye(5)
        partner = np.eye(5)[4]
        facet = (faces, np.zeros(600), partner, None, None, None, None, None)
        self.assertEqual(np.count_nonzero(joint_gain.discounts(c, facet, 0)), 0)
        faces[10, 1] = 1.0
        self.assertRaises(ValueError, joint_gain.discounts, c, facet, 0)


if __name__ == "__main__":
    unittest.main()
