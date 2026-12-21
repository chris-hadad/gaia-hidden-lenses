"""Tests for the three-orbit comparison. Invoke from the repository root."""

import math
import sys
import unittest

from calendar_bound import chooser, fixed, tangent, upper
from draw import records, verify_page, ROOT
from three_orbits import Orbit, STATES, DAYS, measurements, photo, check

FULL = "--full" in sys.argv


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = measurements()

    def test_orbits(self):
        bodies = [Orbit(p) for p in STATES]
        self.assertLess(
            math.dist(bodies[1].position(365), bodies[2].position(365)), 1e-6
        )
        self.assertGreater(
            math.dist(bodies[0].position(365), bodies[2].position(365)), 20.99
        )
        for o, p in zip(bodies, STATES):
            self.assertLess(math.dist(o.location(0), o.initial[0]), 1e-10)
            self.assertGreater(o.a * (1 - o.e), 15.0)
            self.assertLess(o.inc, 60.0)
            self.assertGreater(p[4], 34.0)

    def test_photons(self):
        for p in STATES:
            for t in [-56, 2, 58]:
                im = photo(Orbit(p), t)
                self.assertEqual(len(im), 169)
                self.assertGreater(math.fsum(im.values()), 0.9999999)

    def test_days(self):
        self.assertEqual(len(set(DAYS)), 43)
        self.assertTrue(all(-60 <= t <= 60 and t % 2 == 0 for t in DAYS))
        self.assertTrue(
            all((a - 0.00025) * (b - 0.00025) > c**2 for a, b, c in self.rows)
        )

    def test_seven(self):
        self.assertLess(upper(self.rows)["maximum"], 0.79027)
        self.assertGreater(min(fixed(self.rows)["lower"]), 0.827)
        with self.assertRaises(ValueError):
            upper([(a, b, 0.0) for a, b, _ in self.rows])

    def test_bad_tangent(self):
        with self.assertRaises(ValueError):
            tangent(1.0, 20.0)

    def test_six(self):
        answer = chooser(self.rows)
        self.assertLess(answer["size"], 0.01)
        self.assertGreater(min(answer["lower"]), 0.8034)

    def test_page(self):
        page = (ROOT / "nights.html").read_text(encoding="utf-8")
        verify_page(page, records())
        with self.assertRaises(ValueError):
            verify_page(page.replace("const nights =", "const changed ="), records())
        with self.assertRaises(ValueError):
            verify_page(page + "https:", records())

    def test_clock_inputs(self):
        from timing_loss import time_shift
        from orbit_enclosure import clock_check

        values = time_shift((-56, -54, -52, -48, -46, 2, 4, -2, 6))
        self.assertLess(clock_check(values), 4e-10)
        values[-56][1][0] += 1e-7
        with self.assertRaisesRegex(ValueError, "clock projection"):
            clock_check(values)
        del values[-56]
        with self.assertRaisesRegex(ValueError, "clock coverage"):
            clock_check(values)

    def test_display_rounding(self):
        page = (ROOT / "nights.html").read_text(encoding="utf-8")
        p = records()
        canonical = verify_page(page, p)
        # An independently evaluated entry falls on the other side of a decimal tie.
        k = DAYS.index(-28)
        p[k][1] = 0.41644965746155904
        self.assertNotEqual(round(p[k][1], 9), canonical[k][1])
        self.assertEqual(verify_page(page, p), canonical)
        for value in (canonical[k][1] + 2e-9, math.nan):
            p[k][1] = value
            with self.assertRaisesRegex(ValueError, "nightly values differ"):
                verify_page(page, p)
        p[k][1] = canonical[k][1]
        p[k][0] += 1
        with self.assertRaisesRegex(ValueError, "wrong date"):
            verify_page(page, p)
        with self.assertRaisesRegex(ValueError, "different plotted data"):
            verify_page(page.replace("0.416449658", "0.416449657"), records())


@unittest.skipUnless(FULL, "add --full to check the numerical extension")
class Extension(unittest.TestCase):
    def test_encode(self):
        from finite_scores import correlate, VALUE, PROB
        import numpy as np

        rng = np.random.default_rng(133)
        for k in (1, 3, 6):
            a = rng.integers(0, VALUE + 1, (8, 11), dtype=np.int64)
            b = rng.integers(
                0, PROB // (2 * k + 1) ** 2, (2 * k + 1, 2 * k + 1), dtype=np.int64
            )
            b[:, 0] = 0
            x = np.pad(a, k)
            expected = np.array(
                [
                    [
                        sum(
                            p * q
                            for p, q in zip(
                                x[i : i + 2 * k + 1, j : j + 2 * k + 1]
                                .ravel()
                                .tolist(),
                                b.ravel().tolist(),
                            )
                        )
                        // PROB
                        for j in range(11)
                    ]
                    for i in range(8)
                ]
            )
            np.testing.assert_array_equal(expected, correlate(a, b, k))

    def test_normal(self):
        from finite_scores import normal
        import numpy as np

        x = np.linspace(-12, 12, 10001)
        reference = np.array([0.5 * math.erfc(-t / math.sqrt(2)) for t in x])
        np.testing.assert_allclose(reference, normal(x), rtol=0, atol=1e-13)

    def test_bad_gram(self):
        from finite_scores import cell

        with self.assertRaises(ValueError):
            cell((1.0, 1.0, 0.9999), 0, False)

    def test_rounding(self):
        from finite_scores import cell, PROB
        import numpy as np

        m = measurements()[0]
        x = cell(m, 0, False)
        y = cell(m, 0, True)
        check(x.sum() <= PROB and y.sum() <= PROB, "mass")
        self.assertGreater(
            float((x - y).sum(axis=1) @ np.arange(-180, 181)) / PROB, 0.49
        )


if __name__ == "__main__":
    if FULL:
        sys.argv.remove("--full")
    unittest.main()
