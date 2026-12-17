"""Focused offline controls, including input and sign failures. No catalogue needed."""

from decimal import Decimal as D
import math
from pathlib import Path
import tempfile
import unittest

from analytic import (
    M0,
    ONE,
    R,
    X,
    F,
    constant_h,
    moments,
    normal_check,
    qt,
    target_h,
    target_integral,
)
from bounds import Box, norm, power
import calibrate
import duality
import edges
import geometry
import independent
import joint
import linear
import measure
import one_more
import replay
import slope
import variants
import windows


def fixture():
    ids = measure.ORDER[:-2] + measure.ORDER[-2:][::-1]
    perm = list(range(11)) + [12, 11]
    S = measure.covariance("paper", True)
    return ids, [[S[i][j] for j in perm] for i in perm]


def decode(ids, a):
    labels = "".join(f"{z} opaque {k}\n" for z, k in ids)
    table = "".join(" ".join(map(str, row)) + "\n" for row in a)
    return measure.parse(labels.encode(), table.encode())


class Inputs(unittest.TestCase):
    def test_file_order(self):
        ids, a = fixture()
        self.assertEqual(decode(ids, a), measure.covariance("paper", True))

    def test_positive_definite_swap(self):
        ids, _ = fixture()
        C = measure.covariance("paper", True)
        measure.check_blocks(C)
        with self.assertRaisesRegex(ValueError, "axis assignment"):
            decode(ids, C)

    def test_duplicate(self):
        ids, a = fixture()
        ids[7] = ids[5]
        with self.assertRaisesRegex(ValueError, "identity"):
            decode(ids, a)

    def test_changed_bytes(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d)
            for name in measure.FILES.values():
                (f / name).write_bytes(b"bad\n")
            with self.assertRaisesRegex(ValueError, "wrong v2.6"):
                measure.load(f)
        with self.assertRaisesRegex(ValueError, "original files"):
            measure.covariance("release")

    def test_independent_blocks(self):
        ids, a = fixture()
        a[0][1] = a[1][0] = D(".002")
        with self.assertRaisesRegex(ValueError, "cross-bin"):
            decode(ids, a)

    def test_common_mode(self):
        cells, A, C = linear.linear("contrasts", "paper")
        self.assertEqual(len(A), 11)
        self.assertTrue(all(row[0] == 0 for row in A))
        self.assertTrue(all(A[i][i + 1] == 1 for i in range(11)))
        self.assertLess(C[1][3], 0)
        self.assertEqual(cells[0].a, 1)


class Physics(unittest.TestCase):
    def test_quadrature_and_normal(self):
        self.assertLess(moments(), 1e-58)
        self.assertAlmostEqual(float(normal_check()), 2.486474860524387, 14)
        self.assertTrue(power(D(0)).lo <= D(".05") <= power(D(0)).hi)
        self.assertLess(power(D("2.4864")).hi, D(".8"))
        self.assertGreater(power(D("2.4865")).lo, D(".8"))

    def test_conservation(self):
        self.assertEqual(qt(ONE) + R + M0, 1)
        for x in [ONE, D("1.18"), D(4) / 3, D("2.25"), D("3.4")]:
            h = D("1e-11")
            w = -1 + x * (qt(x + h) - qt(x - h)) / (6 * h * qt(x))
            self.assertLess(abs(w - (-D("1.9") + D("1.2") / x)), D("1e-18"))

    def test_full_match(self):
        rows = independent.check()
        self.assertLess(rows["max_error"], 2e-9)
        a = rows["pairs"][0]
        self.assertGreater(a["radial"][1], a["radial"][0])
        self.assertLess(a["transverse"][1], a["transverse"][0])
        self.assertGreater(
            abs(rows["gentle"][0]["volume"][0] - rows["gentle"][0]["volume"][1]), 0.002
        )
        self.assertGreater(rows["before"], rows["after"])

    def test_matter_edges(self):
        self.assertLess(edges.prefix(M0, False).hi, 0)
        self.assertGreater(edges.prefix(D(".308"), False).lo, 0)
        self.assertLess(edges.prefix(D(".308"), True).hi, 0)
        self.assertGreater(edges.prefix(D(".309"), True).lo, 0)
        self.assertLess(edges.adjusted(X[-1], D(".31")).hi, 0)

    def test_peak_and_early_contrast(self):
        for m, c in [(D(".28"), D(".846")), (D(".288"), D(".823"))]:
            _, peak, _, at_29, at_51 = one_more.start_cap(m, c)
            self.assertLess(peak.hi, c)
            self.assertLess(at_29.hi, at_51.lo)
            self.assertLess(
                target_integral(ONE, one_more.START) + F(one_more.START, X[0], m, c),
                target_integral(ONE, X[0]),
            )

    def test_magnitude_offset(self):
        s = D("1.12")
        self.assertLess(M0 / s, D(".27093"))
        for x in [ONE, D("1.05"), *X]:
            v = qt(x) + (M0 - M0 / s) * x**3
            c = s * v + (s - 1) * R * x**4
            self.assertLess(
                abs(s.sqrt() * constant_h(x, M0, c) / target_h(x) - 1), D("1e-55")
            )

    def test_slope_floor(self):
        with self.assertRaisesRegex(ValueError, "drop"):
            slope.edge(ONE, D("1.1"), M0, Box.exact(1), Box.exact(".5"), D(3), True)

    def test_wrong_order(self):
        cells = geometry.chain(X[:1])
        with self.assertRaisesRegex(ValueError, "monotonicity"):
            geometry.history(cells, M0, [ONE, D(".5")], True)
        with self.assertRaisesRegex(ValueError, "monotonicity"):
            geometry.history(cells, M0, [D(".5"), ONE], False)

    def test_decreasing_midpoint(self):
        x = X[0]
        m = D(".31")
        a, b = D(".25"), D(2)
        h = (constant_h(x, m, a) + constant_h(x, m, b)) / 2
        dur = (F(ONE, x, m, a) + F(ONE, x, m, b)) / 2
        c = 1 / h**2 - m * x**3 - R * x**4
        self.assertGreater(dur - F(ONE, x, m, c), D(".001"))

    def test_exact_origin(self):
        t = variants.Trial(extra="exact-P", metric="paper")
        q = [ONE - M0 - R] + [D(".8")] * (t.n - 1)
        t.check(True, M0, variants.B0, q, M0, M0)
        q[0] += D("1e-15")
        with self.assertRaisesRegex(ValueError, "exact origin"):
            t.check(True, M0, variants.B0, q, M0, M0)

    def test_paper_normal(self):
        for r in replay.rising(["paper"]):
            lo, hi = map(D, r["distance"])
            self.assertTrue(0 < lo <= hi < lo + D(".000001"))
        self.assertLess(D(slope.gentle("paper")["smooth_power_cap"]), D(".066"))

    def test_windows_condition(self):
        for kind in ("shifted", "overlap"):
            bounds = windows.ordering(windows.nodes(kind))
            self.assertGreater(D(bounds[0][0]), D(bounds[1][1]))
        with self.assertRaisesRegex(ValueError, "derivative ordering"):
            windows.ordering((D("1.296"), D("1.510"), D("1.608")))

    def test_illegal_sign(self):
        t = variants.Trial(metric="paper")
        with self.assertRaisesRegex(ValueError, "negative volume"):
            calibrate.rising_support(t, M0, [D(".75")] * t.n, [-1, 1] + [0] * 11)

    def test_volume_axis(self):
        data = independent.compare(0.295)
        vals = measure.target(True)
        self.assertAlmostEqual(float(vals[0]), data["volume"][0], 9)
        wrong = (0.295 * (data["transverse"][0] / 1.295) ** 2 * data["radial"][0]) ** (
            1 / 3
        )
        self.assertGreater(abs(float(vals[0]) - wrong), 1)


class Statistics(unittest.TestCase):
    def test_pair_probability(self):
        for r in (-0.6, 0, 0.35):
            p = joint.bivariate(Box.exact(0), Box.exact(0), Box.exact(r))
            self.assertLessEqual(float(p.lo), 0.25 + math.asin(r) / (2 * math.pi))
            self.assertGreaterEqual(float(p.hi), 0.25 + math.asin(r) / (2 * math.pi))

    def test_likelihood_bound_domain(self):
        with self.assertRaisesRegex(ValueError, "curvature"):
            duality.dual(Box.exact(3), Box.exact(3), Box.exact("-.25"), D(1), D(1))

    def test_tilted_inverse(self):
        C = [[1, D(".020")], [D(".020"), D(".000625")]]
        v = norm(C, [0, D(".04745095935")])
        self.assertTrue(v.lo > D("2.4865") > D(".04745095935") / D(".025"))
        self.assertAlmostEqual(float(v.lo), 0.04745095935 / 0.015, 13)


if __name__ == "__main__":
    unittest.main()
