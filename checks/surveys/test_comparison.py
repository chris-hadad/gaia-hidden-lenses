"""Synthetic tests for the forecasts. New and old coordinates share no data here."""

import unittest
import numpy as np
from comparison import Experiment, Case, B
from algebra import covariance, Residual
from reference import bao


class Metric(unittest.TestCase):
    def setUp(self):
        self.z = np.array(
            [
                0.02,
                0.04,
                0.04,
                0.10,
                0.15,
                0.22,
                0.35,
                0.40,
                0.50,
                0.50,
                0.60,
                1.0,
                1.51,
            ]
        )
        self.ids = np.unique(self.z, return_inverse=True)[1]
        self.g = np.arange(len(self.z)) % 3
        self.r = np.random.default_rng(20261217)
        m = self.r.normal(size=(len(self.z), 5)) * 0.03
        self.c = m @ m.T + np.eye(len(m)) * 0.01
        self.p = covariance(self.c)
        self.d = self.r.normal(size=len(m)) * 0.05
        self.a = self.r.normal(size=13) * 0.08

    def law(self, **spec):
        spec.setdefault("metric", "paper")
        return Experiment(self.p, self.c, self.z, self.g, self.ids, Case(**spec))

    def test_gradients(self):
        # Both covariance signs, density-scaled ruler and a finite signed box.
        for opt in (
            {},
            {"radius": 0.004},
            {"law": "shared"},
            {"rho": 0.8},
            {"rho": -0.2},
            {"price": 0.012},
            {"offsets": "complete"},
        ):
            t = self.law(**opt)
            q = np.linspace(0.74, 0.68, t.curve.n)
            dx = self.r.normal(size=len(q))
            m = 0.3007
            b = B + 0.0001 if opt.get("law") == "shared" else B
            _, g, d = t.evaluate(q, m, b)

            def f(u):
                return t.evaluate(q + u * dx, m + u * 0.001, b + u * 0.0002)[0]

            h = 2.0e-6
            got = (f(h) - f(-h)) / (4 * h)
            expected = g @ dx + d @ [0.001, 0.0002]
            self.assertLess(abs(got - expected), 2e-5 * (1 + abs(expected)))

    def test_direct_coupling(self):
        for rho in [-0.8, 0.2]:
            t = self.law(rho=rho)
            b = np.array(bao.covariance("paper", True), float)
            r = rho * np.outer(b[:, 0] / np.sqrt(b[0, 0]), self.c @ t.v)
            P = covariance(np.block([[b, r], [r.T, self.c]]))
            signal = np.r_[self.a, self.d]
            design = np.vstack([np.zeros((13, t.x.shape[1])), t.x])
            w, s, delta, _ = t.nuisance(self.a, self.d)
            v, u = Residual(P, design).apply(signal)
            np.testing.assert_allclose(u, delta, atol=1e-10)
            np.testing.assert_allclose(np.r_[w, s], v, atol=1e-10)

    def test_price(self):
        # The KKT witness is a normalized difference of weighted group averages.
        for e in [0.005, 0.015, 0.050]:
            t = self.law(price=e)
            a, s, b, cost = t.nuisance(self.a, self.d)
            g = -(t.x.T @ s)
            v = g / (np.sum(abs(g)) / 2)
            self.assertLess(abs(v.sum()), 1e-10)
            self.assertAlmostEqual(v @ b, np.ptp(b), delta=2e-6)
            self.assertAlmostEqual(
                (self.d + t.x @ b) @ s + cost,
                Residual(self.p, t.x, np.outer(v, v) / e**2).gram(self.d),
                delta=3e-6,
            )
            self.assertGreaterEqual(cost, 0.0)

    def test_signed(self):
        for e in [0.004, 0.010]:
            t = self.law(radius=e)
            a, s, b, _ = t.nuisance(self.a, self.d)
            r = b - (max(b) + min(b)) / 2
            self.assertLessEqual(max(abs(r)), 2 * e + 1e-14)
            self.assertAlmostEqual(
                s @ t.x @ r, -2 * e * np.sum(abs(t.x.T @ s)), delta=1e-9
            )
            self.assertAlmostEqual(s.sum(), 0.0, delta=1e-9)


if __name__ == "__main__":
    unittest.main()
