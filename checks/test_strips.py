"""Small standard-library tests for the timing and coverage examples."""

import math
import unittest

import affine
import static_fit
import strips


class Clock(unittest.TestCase):
    def test_inconsistent_interval(self):
        from fractions import Fraction as F

        m = [[F(1), F(k)] for k in (0, 1, 2)]
        y = [F(0), F(2), F(0)]
        self.assertIsNotNone(static_fit.feasible(m, y, [F(1)] * 3))
        self.assertIsNone(static_fit.feasible(m, y, [F(999, 1000)] * 3))

    def test_constant_drift(self):
        data = [(t, 3 + t * 0.125, 59.0) for t in (1, 8, 10, 32)]
        self.assertEqual(affine.radius(data), 0.0)
        self.assertRaises(ValueError, affine.radius, data + [data[0]])

    def test_slip(self):
        # A two-line error in the middle requires a one-line maximum residual.
        points = [(2000 * j, y, 58.9) for j, y in enumerate((0, 2, 0))]
        self.assertAlmostEqual(affine.radius(points), 58.9)
        points[1] = (2000, 2, 117.8)
        self.assertAlmostEqual(affine.radius(points), 58.9 * 4 / 3)
        self.assertAlmostEqual(
            affine.radius([(x * 2 - 3, y + x * 0.01, w) for x, y, w in points]), 58.9 * 4 / 3
        )

    def test_large_times(self):
        t = 247287134822116523
        items = [(5.0, t + j * strips.TDI, k) for j, k in ((0, 2), (4945, 4947), (9890, 9892))]
        self.assertEqual(strips.contrast(*items), 0)
        items[1] = (7.0, items[1][1], 4947)
        self.assertEqual(strips.contrast(*items), 2)
        self.assertEqual(strips.contrast(*[(i, 3 * t + 17, k) for i, t, k in items]), 2)
        changed = (items[2][0], items[2][1] + strips.TDI // 4, items[2][2])
        self.assertAlmostEqual(float(strips.timed(items[2]) - strips.timed(changed)), 0.25)

    def test_coverage(self):
        anchors = [1, 1 + 292968 * 131072]
        self.assertEqual(strips.duplicates(anchors[:1], set(anchors[1:])), set(anchors))
        self.assertEqual(strips.duplicates(anchors[:1], {anchors[1] + 131072}), set())
        self.assertEqual(strips.rule(4, 5, 4, 80), "pass")
        self.assertEqual(strips.rule(3, 4, 4, 80), "miss")
        self.assertEqual(strips.rule(3, 3, 4, 80), "short")
        self.assertEqual(strips.rule(19, 20, 20, 95), "pass")

    def test_bounds(self):
        for n, cut in enumerate(strips.CUTS, 1):
            times = cut * 21_600_000_000
            clock, b = divmod(times // 50, 4096)
            self.assertEqual(strips.era(clock << 17, dict(res_ref_time=b)), strips.PERIODS[n])
            clock, b = divmod(times // 50 - 1, 4096)
            self.assertEqual(strips.era(clock << 17, dict(res_ref_time=b)), strips.PERIODS[n - 1])

    def test_same_visit(self):
        data = {k: [] for k in strips.PERIODS}
        for j in range(6):
            gaps = {
                i + 2: strips.PITCH + (0.15 if i == j else -0.075 if i // 3 == j // 3 else 0)
                for i in range(6)
            }
            data["early"].append((None, gaps, "unknown"))
            self.assertTrue(math.isclose(sum(gaps.values()), 6 * strips.PITCH))
        rows = list(strips.tabulate("NP1", data))
        adj = list(strips.adjacent_table("NP1", data))
        self.assertTrue(all(r["regular"] == 5 and r["available"] == 6 for r in adj[:6]))
        self.assertEqual((rows[0]["compared"], rows[0]["six_regular"], rows[0]["six"]), (0, 0, 6))

    def test_ownership(self):
        s = dict(star="NP2", source_id="100", sample="primary", draw="isolated", isolated="1")
        self.assertEqual(strips.controls_table([s]), {"NP2": "100"})
        for delta in (
            dict(star="../100"),
            dict(source_id="1.0"),
            dict(source_id="1&upload"),
            dict(isolated="0"),
            dict(draw="position"),
        ):
            self.assertRaises(ValueError, strips.controls_table, [s | delta])
        self.assertRaises(ValueError, strips.controls_table, [s, s | dict(star="SP2")])
        self.assertRaises(ValueError, list, strips.archive_urls({"../unsafe": "100"}))


if __name__ == "__main__":
    unittest.main()
