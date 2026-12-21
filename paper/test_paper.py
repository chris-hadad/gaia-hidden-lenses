"""Adversarial tests on synthetic inputs. All failures must stop or give the stipulated answer."""

import unittest
from fractions import Fraction as F
from math import floor, erf, sqrt, exp
from itertools import product
from unittest.mock import patch
import numpy as np
from inputs import BOX, S, log_twenty, shorter, A, B, constants
from cells import lower, normal, Q, integer
import certificate as cert
import floor as robust
from policy import decide, CHAINS


class Test(unittest.TestCase):
    def test_calendar(self):
        self.assertEqual((A, B), CHAINS)
        self.assertEqual(len(set(A + B)), 9)

        def answer(seq, uls):
            seen = []
            it = iter(seq)

            def observe(d):
                seen.append(d)
                return tuple(map(F, next(it)))

            decision = decide(
                observe, None if uls is None else iter(map(F, uls)).__next__
            )
            return seen, decision

        row = [
            (".14", ".03"),
            ("-.43", ".18"),
            (".33", "-.14"),
            (".81", "-.27"),
            ("2.02", "0"),
        ]
        path, ok = answer(row, [".65", ".5", ".1", ".3", ".7"])
        self.assertEqual(path, [-56, -54, 2, 4, -52])
        self.assertTrue(ok)
        self.assertFalse(answer(row, None)[1])
        self.assertTrue(answer([(0, 0)] * 4 + [(0, "2.7")], [0] * 5)[1])
        self.assertTrue(answer([(0, 0)] * 4 + [("2.9", 0)], [0] * 5)[1])
        self.assertTrue(answer([(0, 0)] * 4 + [("3.05", 0)], None)[1])
        self.assertFalse(answer([("18.05", 0)], None)[1])
        self.assertFalse(answer([(18, 0), (5, 0)], None)[1])
        self.assertTrue(answer([(100, 0)] * 5, [0] * 5)[1])
        with self.assertRaises(ValueError):
            decide(lambda t: (float("nan"), 0))
        with self.assertRaises(ValueError):
            decide(lambda t: (1, 0), lambda: 1)

    def test_coupled_shift(self):
        # Including ties, large shifts and a shift smaller than the lattice.
        for i, j, u, a, b in product(
            range(-3, 4), range(-3, 4), range(5), [0, 1, 2, 14], [-9, 0, 1, 2, 14]
        ):
            if b > a:
                continue
            old = [(i + u) // 5, (j + u) // 5]
            fresh = (u - max(b, 0)) % 5
            new = [(i + a + fresh) // 5, (j + b + fresh) // 5]
            self.assertGreaterEqual(new[0], old[0])
            self.assertGreaterEqual(new[0] - new[1], old[0] - old[1])
        # Holding the offset fixed can decrease the lead despite favorable shifts.
        self.assertGreater(floor(0.1) - floor(0.9), floor(0.1 + 0.3) - floor(0.9 + 0.2))

    def test_minorant(self):
        z = np.array([[3, 8, 9], [1, 5, 7], [6, 4, 2]])
        correct = np.array([[z[i:, j:].min() for j in range(3)] for i in range(3)])
        np.testing.assert_array_equal(robust.minorant(z), correct)
        x = np.full((221, 221), 5)
        y = np.full_like(x, 7)
        q = robust.choose(x, y, 0)
        self.assertEqual(q[-1, -1], 5)
        self.assertEqual(q[-2, -1], 5)
        z = robust.choose(y, x, 1)
        self.assertEqual(z[50, 111], 5)
        self.assertEqual(z[50, 112], 7)

    def test_edges(self):
        # Verify orientation, unequal padding, clamping and downward truncation.
        z = np.arange(221 * 221, dtype=np.int64).reshape(221, 221)
        k = np.zeros((361, 361), dtype=np.int64)
        for i, j in [(180, 179), (178, 182), (184, 181)]:
            k[i, j] = 10**12 // 3
        out = robust.step(z, k)
        for i, j in product([0, 1, 100, 218, 219, 220], repeat=2):
            val = sum(
                int(z[min(220, i + a), min(220, j + b)]) * (10**12 // 3)
                for a, b in [(0, -1), (-2, 2), (4, 1)]
                if min(i + a, j + b) >= 0
            )
            self.assertEqual(out[i, j], val // 10**12)

    def test_coefficients(self):
        constants()
        self.assertTrue(BOX(1).lo == S)
        self.assertAlmostEqual(float(log_twenty()), 2.995732273553991)
        with self.assertRaisesRegex(ValueError, "coefficient uncertainty"):
            integer(BOX(0, S), 10)
        z = np.arange(-900, 901) * 10**8
        p = normal(z, "cdf") / Q
        np.testing.assert_allclose(
            p, [0.5 + 0.5 * erf(x / Q / sqrt(2)) for x in z], rtol=0, atol=6 / Q
        )
        np.testing.assert_allclose(
            normal(z, "density") / Q,
            [exp(-0.5 * (x / Q) ** 2) / sqrt(2 * np.pi) for x in z],
            rtol=0,
            atol=6 / Q,
        )
        with self.assertRaisesRegex(ValueError, "conditioning"):
            lower([BOX(1)] * 3, 0)
        with self.assertRaisesRegex(ValueError, "chord"):
            shorter({i: (BOX(1), BOX(1), BOX(1)) for i in range(43)})
        with patch("cells.normal", side_effect=lambda z, which: np.zeros_like(z)):
            with self.assertRaisesRegex(ValueError, "missing mass"):
                lower([BOX(1), BOX(1), BOX(0)], 0)
        with patch(
            "floor.np.polynomial.legendre.leggauss", return_value=([0.0] * 20, None)
        ):
            with self.assertRaisesRegex(ValueError, "brackets"):
                robust.rule()

    def test_terminal(self):
        table = cert.terminal()
        for i, j in product((-220, -4, 0, 18, 220), repeat=2):
            exact = min(1, (0.525 * exp(i / 10) + 0.475 * exp(j / 10)) / 8.6)
            self.assertTrue(-1e-14 <= exact - table[i + 220, j + 220] / 1e8 < 1.01e-8)
        self.assertEqual(len(cert.robustness()), 8)
        self.assertEqual(len(robust.rule()), 20)


if __name__ == "__main__":
    unittest.main()
