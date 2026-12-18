"""Artificial cases for the likelihood, horizon transfer and high-redshift extension."""

import unittest

import numpy as np
from scipy.special import ndtr

from early import L, STAR, DRAG, UNIT, BEND, TARGET_B, covariance
from horizons import sound, piece, rulers, match
from accuracy import closed
from independent import integral, acoustic, check_shape, order
from likelihood import certified, objective, other
from prediction import Sky
from profiles import Curve
from trial import grid
from simulation import margins, regression, certify_tail
from bounded import extent


class Distances(unittest.TestCase):
    def test_scales(self):
        for m, b in ((0.28, 0.020), (0.30, TARGET_B), (0.31, 0.025)):
            for ep in (STAR, DRAG):
                a = closed(m, b, ep)
                x = sound(m, b, 0.0, ep)[0]
                self.assertAlmostEqual(x, a, places=10)
                self.assertLess(sound(m, b, 2.0, ep)[0], x)
            p = acoustic("integrated", m, b, 0.5)
            self.assertGreater(p[0], p[1])
            np.testing.assert_allclose(
                p, rulers("integrated", m, b, 0.5)[:2], rtol=1e-13
            )
        self.assertRaises(ValueError, sound, 0.3, TARGET_B, 1, STAR, 1000)

    def test_ruler_sensitivity(self):
        for law in ("integrated", "scaled"):
            theta = np.array([0.297, 0.0228, 0.64])
            for axis, h in enumerate([1.0e-6, 1.0e-7, 0.1]):
                move = h * np.eye(3)[axis]
                left = np.array(rulers(law, *(theta - move))[:2])
                right = np.array(rulers(law, *(theta + move))[:2])
                expected = np.array(rulers(law, *theta)[2:])[:, axis]
                np.testing.assert_allclose(
                    (right - left) / (2 * h), expected, rtol=1e-7, atol=1e-11
                )

    def test_angle(self):
        p = 0.67
        cold = 140.0
        end = 1.2

        def phi(v):
            return (
                100
                * cold
                / UNIT
                / (1.2 + integral(L, BEND, 0.295, v) + integral(BEND, STAR, 0.295, end))
            )

        a, v, t = match(1.2, 0.295, cold, p, end, "up", phi(0.8))
        self.assertAlmostEqual(v, 0.8, places=11)
        self.assertAlmostEqual(t, phi(0.8), places=12)
        self.assertAlmostEqual(a[0], phi(p), places=12)
        self.assertAlmostEqual(a[1], phi(end), places=12)
        _, v, _ = match(1.2, 0.295, cold, p, end, "local", phi(0.0) - 0.01)
        self.assertEqual(v, 0.0)
        _, v, _ = match(1.2, 0.295, cold, p, end, "local", phi(5.0))
        self.assertAlmostEqual(v, 5.0, places=11)
        self.assertRaises(ValueError, match, 1.2, 0.295, cold, p, end, "down", phi(0.8))
        self.assertLess(piece(L, STAR, 0.295, 1.0), piece(L, STAR, 0.295, 0.1))

    def test_profile(self):
        ends, cells, rad = order()
        curve = Curve([0.1, 0.5, 0.7, 1.1], grid())
        self.assertEqual(len(cells), 33)
        np.testing.assert_array_equal(curve.rad, rad)
        q = [0.7] * 40
        record = dict(sign="down", levels=q, m=0.3, b=0.02244, v=0.4, e=0.1)
        check_shape(record, "down", "global")
        check_shape(dict(record, v=1.0), "down", "local")
        self.assertRaises(
            ValueError, check_shape, dict(record, v=1.0), "down", "global"
        )
        for j in rad:
            levels = q.copy()
            levels[j] = 0.7000000001
            self.assertRaises(
                ValueError, check_shape, dict(record, levels=levels), "down", "local"
            )
        self.assertRaises(ValueError, check_shape, dict(record, e=2.1), "down", "local")

    def test_envelopes(self):
        p = 0.5
        mid = piece(L, BEND, 0.29, p)
        left, right = extent(0.29, p, 3.0)
        l2, r2 = extent(0.29, p, 4.0)
        self.assertTrue(l2 < left < mid < right < r2)
        self.assertRaises(ValueError, extent, 0.29, 0.05, 3.0)

    def test_rational(self):
        self.assertTrue(certify_tail())
        self.assertLess(regression()[1], 0.000198)
        self.assertRaises(ValueError, margins, "scaled", 20)

    def test_three_means(self):
        g = np.array([[10.0, -0.54], [-0.54, 6.64]])
        w = [0.75, 2.27]
        a = certified(g, w)
        self.assertLess(a["dual"], min(a["single"]))
        self.assertAlmostEqual(objective(g, w), other(g, w), places=10)
        self.assertRaises(ValueError, certified, g, [-0.5, 1.0])
        self.assertRaises(ValueError, certified, g + np.array([[0, 0.75], [0, 0]]), w)
        self.assertGreater(objective(g + np.eye(2) * 0.01, w), objective(g, w))

    def test_center_and_simulation(self):
        # Refill offset noise before drawing the conditional residual. Test all cross terms.
        C, a, v = covariance()
        X = np.array([[1.0, 0.0], [0, 1], [1, 0], [0, 1]])
        proj = X @ np.linalg.solve(X.T @ X, X.T)
        mu = np.array([1.0, 2.0, 3.0, 4.0])
        m = mu - proj @ mu
        np.testing.assert_allclose(X.T @ m, 0.0, atol=1e-14)
        r = np.array([0.4, 0.1, 0.1, 0.6])
        # Map four original, four replacement, two density and one new normal coordinates.
        W = np.zeros((7, 11))
        W[:4, :4] = np.eye(4) - proj
        W[:4, 4:8] = proj
        W[4:6, 8:10] = np.linalg.cholesky(C[:2, :2])
        W[-1] = a @ W[4:6] + np.sqrt(v) * r @ W[:4]
        W[-1, -1] = np.sqrt(v * (1 - r @ r))
        got = W @ W.T
        np.testing.assert_allclose(got[:4, :4], np.eye(4), atol=1e-14)
        np.testing.assert_allclose(got[4:, 4:], C, rtol=1e-13)
        np.testing.assert_allclose(got[-1, :4], np.sqrt(v) * r, rtol=1e-13)
        self.assertGreater(abs(r @ m), 0.1)
        self.assertLess(ndtr(-2.0), 0.05)

    def test_gradient(self):
        z = np.linspace(0.01, 1.3, 25)
        g = np.arange(len(z)) % 4
        from unittest.mock import patch
        from reference import bao

        with patch.object(
            bao, "covariance", return_value=bao.covariance("paper", True)
        ):
            sky = Sky((None, g, z, None, np.eye(len(z))))
        n = sky.curve.n
        q = np.linspace(0.65, 0.79, n)
        row = dict(levels=q, m=0.294, b=0.0225, v=0.85, e=1.2)
        rng = np.random.default_rng(24)
        for law in ("scaled", "integrated"):
            state, y, s, fn = sky.forward(row, law)
            ws = rng.normal(size=len(z))
            wy = rng.normal(size=13)
            wd = np.array([40.0, 620.0])
            wt = 578.0
            dq = rng.normal(size=n)
            move = np.array([0.001, 0.00012, 0.3, 0.4])

            def f(h):
                t = dict(
                    zip(
                        ("m", "b", "v", "e"),
                        [row[j] for j in ("m", "b", "v", "e")] + h * move,
                        strict=True,
                    ),
                    levels=q + h * dq,
                )
                a, b, c, _ = sky.forward(t, law)
                return c @ ws + b @ wy + a.old @ wd + a.t * wt

            grad = fn(wy, ws, wd, wt)
            exp = grad[0] @ dq + np.array(grad[1:]) @ move
            h = 0.000002
            self.assertLess(abs((f(h) - f(-h)) / (2 * h) - exp), 0.00001)
