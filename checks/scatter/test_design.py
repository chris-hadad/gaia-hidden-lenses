"""Machine checks on fabricated designs with known geometry and wrong controls."""

from decimal import Decimal
import unittest
import shared  # noqa: F401
import numpy as np
from scipy.stats import chi2, norm

import contrast
import loss
import profiles
import partial
import tails
import trace_bound as t
import selection
import independent


class Design(unittest.TestCase):
    def test_graph(self):
        # Same survey pair, different values. Extra isolated star and parallel edge.
        s = np.array([1, 0, 0, 1, 2, 2, 4, 0])
        ids = np.array([4, 4, 2, 2, 9, 9, 10, 3])
        a, x, n = contrast.forest(ids, s)
        self.assertEqual((len(a), x.shape[1], n), (2, 6, 3))
        rng = np.random.default_rng(31)
        c = rng.normal(0.0, 0.1, (len(s),) * 2)
        c = c @ c.T + np.eye(len(s))
        q, meta = contrast.cycle_operator(np.linalg.inv(c), c, ids, s)
        self.assertEqual(meta["differences"], 3)
        self.assertGreater(meta["max_correlation"], 0.0)
        self.assertLess(np.max(abs(q @ x)), 1e-9)
        a2 = contrast.forest(np.arange(len(s)), s)[0]
        self.assertEqual(len(a2), 0)
        split = ids.copy()
        split[5] = 99
        self.assertEqual(len(contrast.forest(split, s)[0]), 1)
        altered = ids.copy()
        altered[2] = 15
        self.assertGreater(np.linalg.norm(q @ altered), 0.1)
        self.assertLess(np.linalg.norm(q @ ids), 1e-11)

    def test_rank(self):
        a = np.array([[1, 2, 3, 0], [2, 4, 2, 0], [3, 6, 7, 0]], dtype=np.int64)
        np.testing.assert_array_equal(contrast.independent(a), [0, 2])
        self.assertRaises(ValueError, contrast.independent, a.astype(float))
        self.assertRaises(ValueError, contrast.curve, [Decimal(".111119")], [1])
        self.assertRaises(ValueError, contrast.curve, [Decimal(".12")], [1], 0)
        z = [Decimal(i) / 100 for i in range(1, 241)]
        s = np.arange(len(z)) % 3
        x, full, w = contrast.curve(z, s)
        self.assertEqual(x.shape[1], 99)
        y = full[:, -97:] @ (1 + np.arange(97) ** 2)
        p = np.eye(len(z))
        r, b, meta = contrast.all_contrasts(p, p, x, full)
        self.assertLess(np.max(abs(b @ y)), 1e-6)
        self.assertLess(np.max(abs(r @ x)), 1e-6)
        self.assertLess(meta["comparison"], 1e-9)
        costs = profiles.profile_laws(p, z, z, r, len(b), b, w, 2500)
        self.assertEqual(costs["examples"]["wrong_frame"]["energy"], 0)
        self.assertLess(
            costs["examples"]["quadratic"]["energy"],
            costs["costs"]["curve20_bias0_rounded0"]["energy_upper"],
        )
        # Wrong units in the baseline generate a false comparison.
        v = np.array(z, float)
        self.assertGreater(np.linalg.norm(b @ np.log(v)), 0.001)
        self.assertRaises(
            ValueError,
            profiles.envelope,
            np.zeros(2),
            v[:2],
            w[:2],
            2500,
            20,
            0.0,
            True,
        )

    def test_gram(self):
        n = 8
        rng = np.random.default_rng(832)
        mat = rng.normal(size=(n, n))
        a = mat.T @ mat + 0.1 * np.eye(n)
        gb = t.Coordinates([0, 1, 0, 0, 1, 4, 5, 5])
        vec = rng.normal(size=gb.n + len(gb.i))
        np.testing.assert_allclose(gb.hessian(a) @ vec, gb.pull(a @ gb.fill(vec) @ a))
        self.assertAlmostEqual(vec @ gb.pull(a), np.sum(a * gb.fill(vec)))

    def test_certificate(self):
        # On pairs with correlation rho and singleton local blocks the exact
        # minimum shared trace is 2*rho/(1+rho) per pair when R=P.
        rho = 0.35
        c = np.kron(np.eye(5), np.array([[1.0, rho], [rho, 1.0]]))
        p = contrast.sym(np.linalg.inv(c))
        keys = np.arange(10)
        d, z, _ = t.search(c, p, keys)
        a = t.audit(p, c, p, 10, 1e-8, keys, d, z)
        true = 10 * rho / (1 + rho)
        self.assertLess(a["lower"], true)
        self.assertLess(true, a["upper"])
        self.assertLess(a["upper"] - a["lower"], 0.01)
        # Re-labelling the pairs as local eliminates the obstruction.
        same = np.repeat(np.arange(5), 2)
        _, b = t.solve(p, c, p, 10, 1e-8, same)
        self.assertLess(b["upper"], 0.01)
        d[2, 0] = d[0, 2] = 0.01
        self.assertRaises(ValueError, t.audit, p, c, p, 10, 1e-8, keys, d, z)
        self.assertRaises(ValueError, t.audit, p, c, p, 10, 1e-8, keys, -np.eye(10), z)
        self.assertRaises(ValueError, t.audit, p, c, p, 10, 1e-8, keys, d, z * np.nan)
        self.assertFalse(t.exact_positive(np.array([[1.0, 1.0], [1.0, 1.0]])))

    def test_spectral(self):
        for n in (100, 400):
            x = tails.cutoff(n)
            self.assertAlmostEqual(partial.weighted(np.ones(n), x), 0.05, places=9)
            w = np.ones(n)
            w[0] = 2.0
            self.assertAlmostEqual(
                partial.weighted(w, x), tails.reserve(n, 1.0, 1, 2.0), places=9
            )
            w[:10] = 0.04
            self.assertLess(partial.weighted(w, tails.cutoff(n - 10)), 0.05)
        self.assertRaises(ValueError, partial.weighted, np.zeros(25), 10.0)
        self.assertLess(partial.cap(0.93, 5), 0.25)
        self.assertGreater(partial.cap(0.93, 500), 0.8)

    def test_paired(self):
        q = np.arange(16) / 30
        b = np.eye(16)[:10]
        for v in [q, b[2], np.eye(16)[-1]]:
            a, d = partial.matched(v, b)
            self.assertAlmostEqual(a, 2)
            self.assertAlmostEqual(d, 0.93**2)
        self.assertRaises(ValueError, partial.matched, q, b * 2)

    def test_effective_budget(self):
        row = loss.capacity(1000, 0.9, 10)
        self.assertEqual(row["pass_k"] + 1, row["fail_k"])
        self.assertLess(row["ceiling"], 0.8)
        self.assertGreater(row["attained"], 0.8)
        self.assertRaises(ValueError, loss.capacity, 20, 0.94, 0.0)
        self.assertRaises(ValueError, loss.ceiling, 1000, 0.98, 10.0, 200)
        # More extreme eigenvalues can fail the lower tail order above the mean.
        self.assertLess(chi2.cdf(200 / 2, 50), chi2.cdf(200, 100))

    def test_screen(self):
        sd = 0.89
        n = 1200
        small, big = selection.crossover(n, sd)
        for row in small, big:
            lo, hi = independent.interval(n, sd, row)
            self.assertLessEqual(lo, row["upper"])
            self.assertGreaterEqual(hi, row["lower"])
            item = selection.shifted(n, sd, row, 0.0)
            self.assertEqual(item["power_floor"], row["lower"])
            a, p = row["lower_radius"], row["retention"]
            for m in (0.0001, 0.1, 0.7, 1.0, 4.0):
                for width in (a, 2 * a, 10 * a):
                    y = norm.cdf((width - m) / sd) - norm.cdf((-width - m) / sd)
                    v = selection.central(a, sd)
                    factor = max(0.0, 1 - m * m * v / ((v - 1 + p) * 2 * sd**2))
                    self.assertGreaterEqual(
                        max(0.0, y - 1 + p) + 1e-11,
                        factor * (selection.central(width, sd) - 1 + p),
                    )

    def test_record(self):
        import study

        cases = profiles.profile_costs(
            np.eye(3),
            np.array([0.01, 0.02, 0.03]),
            np.zeros(3),
            np.array([1000, 2000, 500]),
            2500,
        )
        self.assertTrue(
            all(set(r) == {"energy_upper", "row_sum_upper"} for r in cases.values())
        )
        exact = study.baseline(120, 80, 0.0)
        shifted = study.baseline(120, 80, 2.0)
        for f, g in zip(exact["powers"], shifted["powers"], strict=True):
            self.assertGreater(f["exact"], g["exact"])
            self.assertGreater(f["rounded"], g["rounded"])
            self.assertGreater(g["exact"], g["rounded"])

    def test_fitted(self):
        # Self-scaling yields a constant norm even as external scale changes.
        rng = np.random.default_rng(72)
        z = rng.normal(size=(50, 120))
        for s in (0.75, 1.0, 1.3):
            q = np.sum((s * z) ** 2, axis=1)
            np.testing.assert_allclose(q / (q / 120), 120)
        self.assertGreater(
            tails.external(120, 25, 1.0)["size_with_known_scale_cut"], 0.1
        )
