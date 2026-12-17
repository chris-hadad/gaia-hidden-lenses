"""Falsification fixtures for support, Gaussian cuts and calibration costs. No catalogue input."""

import unittest
import numpy as np
from scipy.special import ndtr
from algebra import basis, Residual
from directions import rounded, prefix
from accuracy import exact_signs
from profiles import Curve
from boundary import integrate
from corner import wedge, tangent
from pricing import cover
from independent import mirrored
from rivals import dual
from layers import first_cell


class Inference(unittest.TestCase):
    def test_swapped_survivors(self):
        from audit_prices import agree

        a = {(0, 1), (0, 2)}
        b = {(0, 1), (1, 2)}
        agree(a, a, a)
        agree(set(), set(), set())
        for wrong in ((a, a, b), (a, b, a), (b, a, a)):
            self.assertRaises(ValueError, agree, *wrong)

    def test_displayed_guarantee(self):
        from verdict import pair_floor

        for bad in (0.8, 0.80012, 0.8001349):
            self.assertRaises(ValueError, pair_floor, bad)
        pair_floor(0.800135)

    def test_height_accounting(self):
        from profiles import BAO, K

        x = 1 + BAO
        self.assertGreater(
            (K / np.sqrt(0.31 * x**3 + 0.00009 * x**4 + 0.88)).sum(), 113.0
        )
        self.assertLess((K / np.sqrt(0.28 * x**3)).sum(), 151.0)
        self.assertLess(2 * K * (1 - 1 / np.sqrt(x[-1])) / np.sqrt(0.28), 50.0)

    def test_calibration(self):
        g = np.array([0, 0, 1, 2, 1, 3])
        x = basis(g)
        s = rounded(np.array([0.5, -0.5, 1.1, 0.6, -1.1, 0]), x)
        self.assertEqual(int(s.sum()), 0)
        self.assertEqual(abs(x.T @ s).sum(), 0)
        s[0] += 3
        s[2] -= 3
        self.assertEqual(int(s.sum()), 0)
        self.assertGreater(abs(x.T @ s).sum(), 0)
        # A score orthogonal to its own survey columns can still leak into a guard.
        self.assertNotEqual(float(x[:, 0] @ np.array([1, 0, 0, 0, 0, -1])), 0)
        # Opposite, individually attainable shifts need not share a target.
        combinations = [
            (a - b, c - b) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)
        ]
        self.assertTrue(
            any(x == 2 for x, y in combinations)
            and any(y == -2 for x, y in combinations)
        )
        self.assertNotIn((2, -2), combinations)

    def test_signs(self):
        z = np.array([0.01, 0.01, 0.2, 0.21, 0.3, 0.5])
        s = np.array([-4, 5, 2, -2, 1, -2], float)
        exact_signs(z, s)
        self.assertTrue(min(prefix(z, s, mode="width")[0]) >= 0)
        s[3:] = [-2, -2, 1]
        self.assertRaises(ValueError, exact_signs, z, s)
        # Total zero and nonnegative ordinary prefixes need not give the weighted condition.
        wrong = np.array([1.0, -1.0, 0.0, 0.0, 1.0, -1.0])
        self.assertTrue(np.all(wrong.cumsum() >= 0) and not wrong.sum())
        self.assertRaises(ValueError, exact_signs, z, wrong)

    def test_width_argument(self):
        x = np.linspace(0.01, 1.95, 75)
        t = Curve(x, extra=[0.2, 0.44, 0.55])
        u = 0.70
        _, base, _ = t.evaluate(np.full(t.n, u), 0.28)
        for jump in [0.2, 0.44, 0.55]:
            q = np.where(t.centers > jump, 0.001, u)
            _, d, _ = t.evaluate(q, 0.28)
            late = x > 0.2
            self.assertGreater(min(np.diff(x[late] * (d - base)[late])), -1e-9)

    def test_first_cell(self):
        # A corner and a thin slice test the direction of the signed derivative envelope.
        def values(u):
            a = (np.array([0.4, 0.6, 1.2, 2.0]) + np.asarray(u)) ** (-0.5)
            return a, 0.5 * a**3

        q = np.array([0.63, 0.65, 0.7, 0.8])
        A = np.array([1.0, -7.0, 2.0, -3.0])
        B = np.array([0.1, 0.3, 0.0, 1.2])
        h = values(q)[0]
        for left, r in [(0.50, 0.72), (0.62, 0.64), (0.63, 0.63)]:
            upper, _ = first_cell(q, A, B, values, left, r, 100)
            rng = np.random.default_rng(45731)
            for _ in range(100):
                y = np.sort(rng.uniform(left, 5.0, 4))
                y[0] = min(r, y[0])
                f = values(y)[0]
                self.assertLessEqual(A @ (f - h) - B @ np.log(f / h), upper + 1e-10)

    def test_corner(self):
        for tilt, r, t, d in [
            (0.09, 0.20, 0.91, 0.4),
            (0.16, -0.35, 1.25, 0.55),
            (0.06, -0.15, 0.85, 0.1),
        ]:
            y = np.array(0.4)
            g = tangent(tilt, r, t, d)
            x = np.array(-g - tilt * y)
            direct, der = integrate(
                x, y, np.array(r), np.array(t), np.array(d), tilt, n=80
            )
            value, a, b, *_ = wedge(x, y, r, t, d)
            self.assertAlmostEqual(value, direct, places=11)
            self.assertAlmostEqual(b - tilt * a, der, places=11)
            yy = np.linspace(-1.64, 4.0, 120)
            self.assertLess(wedge(-g - tilt * yy, yy, r, t, d)[0].max(), 0.05)
            self.assertGreater(wedge(-g + 0.02 - tilt * yy, yy, r, t, d)[0].max(), 0.05)
            self.assertLess(value, wedge(x, y, r, t, 0.0)[0])

    def test_signal_gram(self):
        G = np.array([[9.5, -0.75], [-0.75, 6.45]])
        w = [0.78, 2.15]
        self.assertAlmostEqual(dual(G, w), mirrored(G, w), places=10)
        self.assertRaises(ValueError, dual, G, [-0.7, 2.1])
        self.assertLess(dual(G, w), ndtr(np.sqrt(G[1, 1]) - 1.644854))

    def test_price_cover(self):
        rng = np.random.default_rng(555)
        Q = rng.normal(size=(6, 6))
        h = 1000 * (np.eye(6) + Q.T @ Q)
        b = rng.normal(size=(6, 2)) * 0.01
        mats, _ = cover(h, b, 0.09, 320, 32)
        for _ in range(80):
            v = rng.normal(size=6)
            v -= v.mean()
            v *= 2 / np.sum(abs(v))
            z = b.T @ v / np.sqrt(0.09**2 + v @ np.linalg.solve(h, v))
            k = round(np.arctan2(z[1], z[0]) * 320 / np.pi) % 320
            self.assertGreater(np.linalg.eigvalsh(mats[k] - np.outer(z, z))[0], -1e-10)
        # Verify the failure of independent-pair accounting after a nuisance fit.
        Y = rng.normal(size=(8, 2))
        X = basis([0, 1, 2, 2, 0, 1, 1, 1])
        v = np.array([1.0, 0.0, -1.0])
        q = Residual(np.eye(8), X, np.outer(v, v) / 0.04**2)
        G = q.gram(Y)
        D = np.vstack([X, v / 0.04])
        d = np.vstack([Y, [0.0, 0.0]])
        full = Residual(np.eye(9), D).gram(d)
        np.testing.assert_allclose(G, full, atol=1.0e-11)


if __name__ == "__main__":
    unittest.main()
