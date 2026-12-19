"""Post-design diagnostics. No observation inputs."""

import unittest
import shared  # noqa: F401
import numpy as np
from scipy.stats import chi2
from decimal import Decimal as D
import paired_solver as opt
import oracle
import partial
import rounded
import contrast
import precision_check
import selection
import tails


class Variants(unittest.TestCase):
    def test_paired(self):
        # Nonidentical matrix factors and more than one distinct off-diagonal variable.
        from trace_bound import Coordinates

        rng = np.random.default_rng(918)
        keys = np.array([0, 1, 0, 0, 1, 2, 2, 4])
        sub = Coordinates(keys)
        u = rng.normal(size=(8, 8))
        v = rng.normal(size=(8, 8))
        a = u.T @ u + 0.05 * np.eye(8)
        b = v.T @ v + 0.2 * np.eye(8)
        w = rng.normal(size=8 + len(sub.i))
        self.assertLess(
            np.max(
                abs(
                    opt.product_hessian(sub, a, b) @ w
                    - sub.pull(contrast.sym(a @ sub.fill(w) @ b))
                )
            ),
            1e-9,
        )
        rho = 0.9
        d = np.kron(np.eye(20), np.array([[1.0, rho], [rho, 1.0]]))
        p = contrast.sym(np.linalg.inv(d))
        _, rec = opt.solve(p, d, p, 40, 1e-8, np.arange(40))
        self.assertLess(rec["lower"], 40 * rho / (1 + rho))
        self.assertGreater(rec["upper"], 40 * rho / (1 + rho))
        self.assertLess(rec["upper"] - rec["lower"], 0.012)

    def test_uniform(self):
        e = np.eye(150)
        p = oracle.full(e, e, e * 0.38)
        for s, r, bound in zip(tails.SD, p["oracle"], p["caps"], strict=True):
            self.assertAlmostEqual(
                r["chance"], tails.power(150, (0.38 + 0.62 * s * s) ** 0.5), places=9
            )
            self.assertLess(r["chance"], bound)
        self.assertRaises(ValueError, oracle.full, e, e, e * 1.01)

    def test_fixed_bound(self):
        n = 500
        c = tails.cutoff(n)
        a = np.ones(n)
        a[:90] = 0.1
        self.assertGreater(partial.weighted(a, c), chi2.cdf(c, n - 81))
        self.assertRaises(
            ValueError,
            oracle.copy_bounds,
            n,
            550,
            {"lower": 1.0, "upper": 2.0},
            {"energy": 0.0},
        )

    def test_matching(self):
        # A full mixture matches the target with a strictly positive fixed-effect covariance.
        c = np.array([[1.0, 0.6], [0.6, 1.0]])
        d = 0.4 * np.eye(2)
        p = np.linalg.inv(c)
        for s in tails.SD:
            fixed = c - s * s * d
            mix = s * s * (c - d)
            self.assertGreater(min(np.linalg.eigvalsh(fixed)), 0.05)
            np.testing.assert_allclose(s * s * d + mix, s * s * c)
            self.assertAlmostEqual(
                np.trace(p @ fixed), 2 * (1 - s * s) + s * s * np.trace(p @ (c - d))
            )

    def test_grid_and_shift(self):
        rng = np.random.default_rng(431)
        for p, mono in ((0.98, True), (0.99, False)):
            a, b = selection.clips(0.93, p, mono)
            q = rounded.axis(0.93, p, a, b, 64, mono)
            w = rounded.axis(0.93, p, a, b, 64, mono, True)
            np.testing.assert_allclose(q, w, rtol=1e-10, atol=1e-12)
            x = rng.normal(size=100)
            y = x + rng.uniform(-0.001, 0.001, size=100)

            def f(z):
                return np.sqrt(np.clip(z * z, a, b).sum())

            self.assertLessEqual(abs(f(x) - f(y)), np.linalg.norm(x - y))
            ref = rounded.interval(1500, 0.93, p, mono, 1.0, 0.02, 128, True)
            lost = rounded.interval(1500, 0.93, p, mono, 2.0, 0.06, 128, False)
            self.assertLess(lost["lower"], ref["lower"])
            self.assertLess(lost["threshold"], ref["threshold"])

    def test_beta(self):
        from decimal import localcontext

        with localcontext() as ctx:
            ctx.prec = 60
            val = precision_check.beta(1, 1, D(".5"))
            self.assertLess(abs(val - D(".5")), D("1e-37"))
            self.assertLess(
                abs(precision_check.beta(2, 4, D(".6")) - D(".84")), D("1e-37")
            )
