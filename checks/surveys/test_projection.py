"""No source data. Synthetic and deliberately wrong transformations."""

import unittest
import numpy as np
import algebra as a


class Projection(unittest.TestCase):
    def setUp(self):
        self.x = np.array([0, 1, 1, 0, 1, 2, 2, 3, 4])
        self.keys = np.array([0, 0, 0, 1, 2, 2, 3, 3, 4])
        self.X = a.basis(self.x)
        g = np.random.default_rng(93)
        h = g.normal(size=(9, 9))
        self.c = h @ h.T + np.eye(9)
        self.p = a.covariance(self.c)
        self.d = g.normal(size=(9, 3))

    def test_nuisance(self):
        x = self.X
        p, c = self.p, self.c
        self.assertEqual(a.basis(self.x, self.x == 1).shape[1], 5)
        step = self.keys == 0
        both = a.basis(self.x, step)
        self.assertEqual(both.shape[1], 6)
        for design in (x, both, a.basis(step)):
            a.two_ways(p, c, design, self.d)
            np.testing.assert_allclose(
                a.Residual(p, design).apply(design)[0], 0, atol=1e-11
            )
        self.assertRaises(
            ValueError, a.check_rank, np.column_stack([x, np.ones(len(x))]), 6
        )
        self.assertRaises(ValueError, a.basis, self.x, 2 * step)
        # All-singleton and no-repeat limits.
        np.testing.assert_allclose(a.Residual(p, np.eye(9)).gram(self.d), 0, atol=1e-12)
        self.assertEqual(a.repeat_blocks(c, x, np.arange(9))[-1].sum(), 0)

    def test_graph(self):
        a.repeat_equivalence(self.p, self.c, self.X, self.keys, self.d)
        f, j, k, v, h, u, e, r, b, cond, t, info = a.repeat_blocks(
            self.c, self.X, self.keys
        )
        self.assertEqual(np.linalg.matrix_rank(info), 3)
        self.assertEqual(len(j), 4)
        self.assertEqual(len(set(a.components(self.X, j, k))), 2)
        self.assertFalse(np.any(info[-1]))
        self.assertGreater(np.linalg.norm(t - h), 0.1)
        np.testing.assert_allclose(cond + b @ u @ b.T, v, atol=1e-12)
        s = self.d[self.keys]
        val = a.Residual(self.p, self.X).gram(s)
        np.testing.assert_allclose(
            val, a.Residual(a.covariance(cond), t, info).gram(s[f]), atol=1e-10
        )
        for bad in [
            a.Residual(a.covariance(cond), h, info),
            a.Residual(a.covariance(v), h, info),
        ]:
            self.assertGreater(np.linalg.norm(val - bad.gram(s[f])), 1e-5)
        # Forest within each key is independent as a linear map. A triangle is singular.
        tri = np.vstack(
            [np.eye(3)[i] - np.eye(3)[j] for i, j in [(0, 1), (1, 2), (0, 2)]]
        )
        self.assertEqual(np.linalg.matrix_rank(tri @ self.c[:3, :3] @ tri.T), 2)
        self.assertRaises(ValueError, a.check_rank, tri, 3)
        self.assertGreater(
            np.linalg.norm(info - e.T @ np.diag(1 / u.diagonal()) @ e), 1e-3
        )

    def test_rank_after_averaging(self):
        ids = np.repeat(np.arange(4), 2)
        groups = np.tile([0, 1], 4)
        x = a.basis(groups)
        c = np.eye(8)
        f, _, _, v, h, _, _, _, _, cond, t, info = a.repeat_blocks(c, x, ids)
        signal = np.array([0.0, 1.0, 2.0, 3.0])
        ref = a.Residual(c, x).gram(signal[ids])
        for m, d in [(v, h), (cond, t)]:
            self.assertRaises(ValueError, a.Residual, a.covariance(m), d)
            # Here symmetry proves the two columns are identical. Eliminate one explicitly.
            np.testing.assert_array_equal(d[:, 0], d[:, 1])
            model = a.Residual(a.covariance(m), d[:, :1])
            self.assertEqual(model.rank, 1)
            self.assertAlmostEqual(model.gram(signal), ref)
        full = a.Residual(a.covariance(cond), t, info)
        self.assertEqual(full.rank, 2)
        self.assertAlmostEqual(full.gram(signal), ref)
        self.assertEqual(len(f), 4)

    def test_weak_nuisance(self):
        ids = np.array([0, 0, 1, 1])
        x = a.basis([0, 1, 0, 1])
        eps = 1.0e-12
        c = np.diag([1.0, 1.0, 1.0 - 2 * eps, 1.0 + 2 * eps])
        _, _, _, _, h, _, _, _, _, cond, t, _ = a.repeat_blocks(c, x, ids)
        self.assertGreater(abs(np.linalg.det(t)), 1e-13)
        self.assertRaises(ValueError, a.Residual, a.covariance(cond), t)
        self.assertRaises(ValueError, a.certify_means, a.covariance(c), ids, x, h, t)
        # Distinct singleton supports provide a positive full-rank control.
        ids = np.array([0, 0, 1, 2])
        _, _, _, _, h, _, _, _, _, _, t, _ = a.repeat_blocks(c, x, ids)
        self.assertEqual(a.certify_means(a.covariance(c), ids, x, h, t), [2, 2])
        # A nonzero approximate minor cannot rescue exact rank loss.
        self.assertRaises(
            ValueError,
            a.certify_means,
            np.eye(4),
            np.array([0, 0, 1, 1]),
            x,
            np.eye(2),
            np.eye(2),
        )

    def test_spurious(self):
        # One redshift shared by all keys does not make them one candidate.
        _, j, k = a.edges(self.keys)
        _, b, d = a.edges(np.zeros(9))
        self.assertGreater(
            len(set(a.components(self.X, j, k))), len(set(a.components(self.X, b, d)))
        )
        ids = np.array([0, 1, 1, 2, 3, 4, 5, 6, 7])
        blocks = a.repeat_blocks(self.c, self.X, ids)
        self.assertEqual(np.max(abs(blocks[-1])), 0)
        self.assertGreater(np.linalg.norm(blocks[3] - blocks[9]), 0)

    def test_split(self):
        # Independent offsets for the extra measurements reproduce deleting them.
        f, j, _ = a.edges(self.keys)
        keep = np.isin(np.arange(9), f)
        p = a.marginal(self.p, keep)
        x = self.X[:, self.X[f].sum(axis=0) > 0]
        r = a.Residual(self.p, np.column_stack([x, np.eye(9)[:, j]]))
        np.testing.assert_allclose(
            r.gram(self.d), a.Residual(p, x[f]).gram(self.d[f]), atol=1e-12
        )
        np.testing.assert_allclose(a.covariance(p), self.c[np.ix_(f, f)], atol=1e-12)
        self.assertGreater(np.linalg.norm(p - self.p[np.ix_(f, f)]), 1e-3)
        self.assertRaises(np.linalg.LinAlgError, a.covariance, -self.p)


if __name__ == "__main__":
    unittest.main()
