"""Targeted positive, adverse and refusal fixtures on synthetic data only."""

import unittest
from functools import partial
import numpy as np
from certified import signed
from profiles import Curve, Law, Case, objective
from projections import basis
from rule import verify_direction, polynomial
from dual3 import dual
from joint3 import support
from reference import a, bao
from trial import grid
from boundary import maximum


# Self-contained fixtures use the paper errors. Full replay requires the pinned release.
scenario = partial(Case, metric="paper")


class Science(unittest.TestCase):
    def test_exact_profile(self):
        t = Curve(np.linspace(0.006, 2.32, 121), grid())
        np.testing.assert_allclose(
            t.T, np.array(bao.target(True), float), atol=1e-10, rtol=0
        )
        self.assertRaises(ValueError, t.evaluate, np.zeros(t.n), 0.30)
        x = t.points + 1

        def q(x):
            return 0.69991 * x ** (-2.7) * np.exp(3.6 * (1 - 1 / x))

        rescaled = 1.12 * q(x) + 0.12 * (0.30 * x**3 + 0.00009 * x**4)
        self.assertGreater(np.diff(rescaled).min(), 0)
        self.assertGreater(float(a.NEED), 2.48647485)
        self.assertLess(float(a.NEED), 2.48647487)

    def test_projection_risk(self):
        r = np.random.default_rng(52)
        z = np.linspace(0.002, 2.4, 111)
        p = r.normal(size=(len(z), 15))
        p = p @ p.T + np.eye(len(z))
        d = r.normal(size=len(z))
        step = (z <= 0.10).astype(float)
        laws = [Law(p, z, k) for k in ("full", "spline", "plus")]

        def norm(law, v, eps):
            _, w, _, b = law.weigh(scenario(step=eps))(np.zeros(13), v)
            return w @ (v + step * b)

        base = norm(laws[0], d, 0) - norm(laws[2], d, 0)
        for eps in [0.0, 0.004, 0.01, 1.0]:
            high, low, plus = [norm(law, d, eps) for law in laws]
            self.assertLessEqual(low, plus + 1e-9)
            self.assertAlmostEqual(high - plus, base, 9)
        self.assertAlmostEqual(
            norm(laws[0], d + 17.4 + step * 0.04, 1), norm(laws[0], d, 1), 8
        )
        self.assertRaises(ValueError, laws[1].weigh, scenario(rho=0.2))
        self.assertRaises(ValueError, laws[0].weigh, scenario(step=0.04, random=0.02))

    def test_tied_order(self):
        from free import clip

        z = np.array([0.05, 0.05, 0.07, 0.15, 0.35])
        a = clip(z, np.array([1.0, -1.0, 0.0, 1.0, -1.0]))
        b = clip(z, np.array([-1.0, 1.0, 0.0, 1.0, -1.0]))
        np.testing.assert_array_equal(a[:3], [1.0, -1.0, 0.0])
        np.testing.assert_array_equal(b[:3], [0.0, 0.0, 0.0])

    def test_single_power(self):
        from independent import single_power

        self.assertAlmostEqual(single_power(float(a.NEED), {"power": 0.8}), 0.80001, 10)
        self.assertRaises(ValueError, single_power, float(a.NEED), {"power": 0.799})

    def test_signed_weights(self):
        z = np.linspace(0.003, 2.26, 151)
        s = np.where(z <= 0.2, 1.0, -1.0)
        w = signed(s, z, True)
        self.assertLess(abs(w[z <= 0.1].sum()), 1e-10)
        self.assertLess(abs(w.sum()), 1e-10)
        self.assertRaises(ValueError, verify_direction, z, -w, 0)
        self.assertRaises(ValueError, signed, s, z, False)
        self.assertRaises(ValueError, polynomial, list(map(a.dec, z)), [1.0, 2.0])

    def test_gaussian(self):
        for r in [-0.2, 0, 0.15]:
            for w in [0.05, 0.12, 0.19]:
                c = support(w, r)
                self.assertLess(maximum(w, -c, r), 0.05)
                self.assertGreater(maximum(w, -c + 0.001, r), 0.05)
        self.assertRaises(ValueError, dual, np.eye(2), [-1, 1])
        self.assertRaises(ValueError, support, 0.0, 0.12)

    def test_reverse(self):
        z = np.linspace(0.002, 1.95, 95)
        p = np.eye(len(z))
        t = Curve(z, grid())
        q = np.linspace(0.69, 0.9, t.n)
        for c in [
            scenario(),
            scenario(step=0.004),
            scenario(random=0.01),
            scenario("shared"),
            scenario(rho=0.8),
        ]:
            law = Law(p, z, c=p)
            op = objective(law, c, t)
            m, b = 0.298, 0.0225
            cost, r, v, _ = op(q, m, b)

            def f(x):
                return op(q + x[:-2], m + x[-2], b + x[-1])[0]

            for dr in np.eye(t.n + 2)[[1, 9, -2, -1]]:
                d = (f(1.0e-7 * dr) - f(-1.0e-7 * dr)) / 4.0e-7
                self.assertLess(abs(dr @ np.r_[r, v] - d), 0.0002)

    def test_third_basis(self):
        z = list(map(a.dec, np.linspace(0.002, 2.4, 150)))
        y = basis(z)
        self.assertEqual(np.linalg.matrix_rank(y), 23)
        d = polynomial(z, np.linspace(-0.1, 1.0, 23))
        fit = y @ np.linalg.lstsq(y, d, rcond=None)[0]
        np.testing.assert_allclose(fit, d, atol=1e-11)
