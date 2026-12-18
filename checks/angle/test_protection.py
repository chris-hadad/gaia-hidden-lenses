"""Adversarial synthetic coverage, pricing and precision fixtures."""

import unittest
import numpy as np
from scipy.special import ndtr

from common import HERE, regular
from profiles import Curve
from simulation import UNIT
from projection import exact_signs
import ramps
from layers import first_cell
from corner import wedge, tangent
from boundary import integrate
from accuracy import closed
from early import DRAG
from neighbors import shortening, two_dimensional
from decision import bounds
from stress import envelope


class Protection(unittest.TestCase):
    def test_proposal_integrity(self):
        from unittest.mock import patch
        import io
        from pathlib import Path

        path = HERE / "choices.json"
        valid = regular(path)
        altered = bytes([valid[0] ^ 1]) + valid[1:]
        with patch.object(Path, "open", return_value=io.BytesIO(altered)):
            self.assertRaisesRegex(ValueError, "unrecognized input", regular, path)

    def test_matter_interpolation(self):
        from fractions import Fraction
        from scale import MBAND, HIGH, surfaces

        low, high = (Fraction(str(v)) for v in MBAND)
        for law in ("scaled", "integrated"):
            m = surfaces(law)[0]
            self.assertEqual((m[0], m[-1]), MBAND)
            self.assertLess(np.max(abs(np.diff(m) - 0.00005)), 1e-15)
            step = (high - low) / (len(m) - 1)
            error = Fraction(5, 2) * Fraction(str(HIGH)) * 200 * (step / low) ** 2 / 8
            self.assertGreater(error, Fraction(1, 10**6))
            self.assertLess(error, Fraction(3, 10**6))
            self.assertLess(error, Fraction(2, 10**5))

    def test_display(self):
        bounds(0.8000837, 0.8012917, (80.007, 80.13))
        for a, b in (
            (0.80006999, 0.8012917),
            (0.80, 0.8012917),
            (0.801, 0.8008),
            (0.80008, 0.8013001),
        ):
            self.assertRaises(ValueError, bounds, a, b, (80.007, 80.13))
        self.assertRaises(ValueError, bounds, 0.799, 0.801, (79.89, 80.11))

    def test_ramps(self):
        z = np.array([0.04, 0.20, 0.35, 0.5, 0.8, 1.1])
        # One late suffix is positive but its hinges can all be nonpositive.
        s = np.array([6, -1, -2, -1, 9, -11], dtype=np.int64)
        self.assertEqual(s.sum(), 0)
        self.assertGreater(np.sum(s[-2:] / z[-2:]), 0)
        self.assertTrue(np.min(s.cumsum()) >= 0)
        self.assertRaises(ValueError, exact_signs, z, s / 1.0e9)
        ramps.verify(z, s)
        self.assertTrue(np.min(ramps.constraints(z) @ s) > -1e-10)
        for bad in (np.array([-1, 1, 0, 0, 0, 0]), np.array([3, 0, 0, 0, -4, 1])):
            self.assertRaises(ValueError, ramps.verify, z, bad.astype(np.int64))
        self.assertRaises(ValueError, ramps.verify, z, s + 1)

    def test_convex_transformation(self):
        # The convexity is in -z^-3, without a general convexity claim in redshift.
        z = np.linspace(0.20, 2.33, 119)
        t = Curve(z, [0.20, 0.25, 0.4, 0.9, 1.8], 16)
        examples = 0
        for u in (0.52, 0.71, 1.3):
            for change in (0.2, 0.25, 0.4, 0.9, 1.8):
                levels = np.full(t.n, u)
                base = t.evaluate(levels, 0.28)[1]
                levels[t.centers > change] = 0.0001
                obs = t.evaluate(levels, 0.28)[1]
                H = z * (obs - base)
                slope = np.diff(H) / np.diff(-(z**-3))
                self.assertGreater(min(slope), -1.0e-8)
                self.assertGreater(min(np.diff(slope)), -1.0e-8)
                if np.min(np.diff(H, 2)) < -1e-6:
                    examples += 1
        self.assertGreater(examples, 0)

    def test_chords(self):
        v = np.array([[0.2, 0.0], [0.2, 0.2], [-0.2, -0.2]])
        # Endpoint/chord estimates must dominate the moment of .2 |X+Y|.
        first, second = two_dimensional(np.zeros(3), v)
        self.assertGreater(first, 0.2 * 2 / np.sqrt(np.pi))
        self.assertGreater(second, 0.08)
        for m in (0.28, 0.30, 0.31):
            b = np.linspace(0.02, 0.025, 81)
            f = float(UNIT) / closed(m, b, DRAG)
            self.assertLess(max(np.diff(f, 2)), 0.0)
        m = np.linspace(0.28, 0.31, 81)
        f = 1 / (np.sqrt(m) * closed(m, 0.02244, DRAG))
        self.assertGreater(min(np.diff(f, 2)), 0.0)

    def test_no_free_saving(self):
        # Identical inequalities do not buy an increase. Nor does spending a new
        # independent direction on a block assumed to have just one varying slope.
        rows = np.zeros((600, 5))
        rows[:, 0] = 1.0
        partner = np.eye(5)[4]
        for bound in (np.zeros(len(rows)), np.arange(len(rows)) * 1e-6):
            self.assertRaises(
                ValueError, shortening, np.eye(5), rows, bound, partner, 0, [], 0.001
            )
        rows[:, 1] = np.arange(600) * 0.001
        self.assertRaises(
            ValueError,
            shortening,
            np.eye(5),
            rows,
            np.zeros(600),
            partner,
            0,
            [],
            0.001,
        )

    def test_credit_threshold(self):
        # For three symmetrically spaced slopes, passing the other two costs
        # at least rate*|Z| on a centered draw. Moving the conditional mean hurts.
        z = np.linspace(0.0, 4.0, 2001)
        w = 2 * np.diff(ndtr(z))
        rate = 0.03
        for cut in (0.003, 0.01, 0.05):

            def cond(m):
                return ndtr(cut / rate - m) - ndtr(-cut / rate - m)

            self.assertLess(cond(0.1), cond(0))
            self.assertLess(cond(-0.5), cond(0))
        f = np.minimum(rate * z[:-1], 0.02)
        credit = w @ (f - 5 * f**2)
        for g in (0.2, 1, 4, 8):
            value = w @ np.exp(-g * f) + 2 * ndtr(-4.0)
            self.assertLess(value, np.exp(-g * credit))

    def test_denied_sign(self):
        # A change confined to a short interval after the pivot is a real late direction.
        z = np.array([0.01, 0.20, 0.25, 0.50, 0.7, 0.9])
        t = Curve(z, [0.2, 0.5, 0.7])
        v = np.array([0, 0, 0, 0, -1, 1], dtype=np.int64)
        self.assertRaises(ValueError, ramps.verify, z, v)
        base = t.evaluate(np.full(t.n, 0.72), 0.28)[1]
        q = np.where(t.centers > 0.7, 0.1, 0.72)
        self.assertGreater(v @ (t.evaluate(q, 0.28)[1] - base), 0)

    def test_first_cell(self):
        def atoms(u):
            a = 1 / np.sqrt(np.array([0.4, 0.6, 1.2, 2.0, 300.0]) + np.asarray(u))
            return a, 0.5 * a**3

        q = np.array([0.63, 0.65, 0.7, 0.8, 0.8])
        a = np.array([1.0, -7.0, 2.0, -3.0, 10.0])
        b = np.array([0.1, 0.3, 0.0, 1.2, 0.0])
        ref = atoms(q)[0]
        for lo, hi in ((0.52, 0.72), (0.62, 0.64), (0.63, 0.63)):
            cap, _ = first_cell(q, a, b, atoms, lo, hi, 120)
            rng = np.random.default_rng(468)
            for _ in range(200):
                y = np.sort(rng.uniform(lo, 5.0, 5))
                y[0] = min(hi, y[0])
                w = atoms(y)[0]
                self.assertLessEqual(a @ (w - ref) - b @ np.log(w / ref), cap + 1e-11)

    def test_active_set(self):
        rng = np.random.default_rng(6)
        x = rng.normal(size=199)
        for slopes in (np.ones(88), np.arange(88.0), rng.normal(size=88)):
            b = rng.normal(size=len(slopes))
            np.testing.assert_allclose(
                envelope(slopes, b, x),
                np.min(np.outer(slopes, x) + b[:, None], axis=0),
                atol=1e-10,
            )

    def test_wedge(self):
        for k, r, t, d in (
            (0.15, 0.15, 0.69, 0.45),
            (0.08, -0.31, 1.06, 0.5),
            (0.02, -0.08, 1.4, 0.3),
        ):
            g = tangent(k, r, t, d)
            y = np.linspace(-1.64, 4.0, 301)
            x = -g - k * y
            p, a, b, *_ = wedge(x, y, r, t, d)
            v, der = integrate(x, y, r + 0 * x, t + 0 * x, d + 0 * x, k, 80)
            np.testing.assert_allclose(p, v, atol=1e-11)
            np.testing.assert_allclose(b - k * a, der, atol=1e-11)
            self.assertLess(max(v), 0.05)
            self.assertGreater(max(wedge(x + 0.005, y, r, t, d)[0]), 0.05)
