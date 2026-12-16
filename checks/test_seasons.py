"""Independent controls for the six-visit example. Offline, standard library only."""

from itertools import combinations
from math import cos, fsum, hypot, pi, sin, sqrt
import unittest

from seasons import CASES, YEAR, A, equality, peak, position, project, score, shift


class Dates(unittest.TestCase):
    def test_best_flexible(self):
        from seasons import certificate, witnesses

        w = witnesses()["edge-revised"]
        lower, upper = certificate("edge-revised", w)
        self.assertAlmostEqual(lower, 0.635514666, places=7)
        self.assertLess(upper - lower, 1.0e-7)
        for bad in (
            dict(precision=[0.0] * 6),
            dict(days=[0] * 6),
            dict(line=[0.0] * 5),
            dict(days=[-980, *w["days"][1:]]),
        ):
            with self.assertRaises(ValueError):
                certificate("edge-revised", w | bad)

    def test_image_root(self):
        for x, y in [(500.0, 0.0), (-200.0, 100.0), (0.0, 0.001)]:
            a, b = shift(x, y)
            r = hypot(x + a, y + b)
            self.assertAlmostEqual(r - A / r, hypot(x, y), places=9)
            self.assertGreater(a * x + b * y, 0.0)

    def test_tied_minima(self):
        for case in CASES.values():
            for change in [0.0, 1.0]:
                t = peak(case, change)
                self.assertTrue(abs(t) < 0.5)
                d = hypot(*position(t, case, change))
                for j in range(-3300, 3301):
                    self.assertGreaterEqual(hypot(*position(j / 1500, case, change)), d - 1.0e-9)
            self.assertGreater((peak(case, 1.0) - peak(case, 0.0)) * YEAR, 300.0)

    def test_separation_cut(self):
        case = CASES["edge"]
        self.assertEqual(score(case, "nominal")["lost"], [2, 3])
        self.assertEqual(score(case, "hedge")["lost"], [3])
        self.assertEqual(score(case, "nominal", resolution=0)["lost"], [])
        self.assertEqual(score(case, "nominal", omit=2), score(case, "nominal"))
        self.assertAlmostEqual(score(case, "spare")["power"], 0.763063, places=5)

    def test_project(self):
        t = [-2, -1, 0, 1, 2, 3]
        rows = []
        for x in t:
            rows.extend([[1, 0, x, 0, cos(2 * pi * x)], [0, 1, 0, x, sin(2 * pi * x)]])
        r = project(rows, [x * x for x in t for _ in range(2)])
        self.assertGreater(hypot(*r), 1)
        for col in zip(*rows):
            self.assertAlmostEqual(fsum(u * v for u, v in zip(r, col)), 0.0, places=9)
        self.assertEqual(project([], []), [])

    def test_six_and_five(self):
        for case in CASES.values():
            for rule, days in case.dates.items():
                self.assertEqual(len(set(days)), 6)
                self.assertTrue(all(abs(x - y) >= 7 for x, y in combinations(days, 2)))
                self.assertTrue(all(abs(x) <= 2.5 * YEAR and x % 7 == 0 for x in days))
                all_six = score(case, rule, 0)["known"]
                after = [score(case, rule, 0, j)["known"] for j in range(6)]
                self.assertLessEqual(min(after), sqrt(0.75) * all_six + 1e-10)
                self.assertLessEqual(max(after), all_six + 1e-10)
        z, w = equality()
        self.assertAlmostEqual(z, 3.851964734, places=8)
        self.assertAlmostEqual(max(w[1:]) / w[0], 0.75, places=9)

    def test_wrong_season(self):
        case = CASES["tie"]
        first = score(case, "nominal", 0)
        last = score(case, "nominal", 1)
        self.assertLess(abs(first["power"] - last["power"]), 0.000002)
        most = score(case, "nominal", 0, 0)
        close = score(case, "nominal", 0, 2)
        self.assertLess(most["known"], close["known"])
        self.assertAlmostEqual(1 - (most["known"] / first["known"]) ** 2, 0.684, places=3)
        for bad in [
            dict(rule="guess"),
            dict(rule="hedge", resolution=-1),
            dict(rule="spare", omit=6),
        ]:
            with self.assertRaises(ValueError):
                score(case, **bad)


if __name__ == "__main__":
    unittest.main()
