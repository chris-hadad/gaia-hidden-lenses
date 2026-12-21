"""Positive lower sums for the three-orbit paper. Only integer arrays enter the proof."""

from functools import lru_cache
from math import factorial
import numpy as np
from inputs import o, BOX, S, check

Q = 10**10
BIG = 10**14
P = 10**12
R = 180
TOL = 300000  # missing mass in trillionths
INT = np.int64


def integer(z, unit):
    bottom = z.lo * unit // S
    check((z.hi * unit - bottom * S) < 2 * S, "coefficient uncertainty")
    return bottom


@lru_cache(maxsize=1)
def polynomials():
    """At i/100, enclose Phi and its first six Taylor coefficients."""
    base = sum((-BOX(1) / 20000) ** k / factorial(k) for k in range(12)).guard(0)
    check(20000**12 * factorial(12) > S, "base tail")
    density = []
    integral = []
    for i in range(801):
        z = BOX(i) / 100
        f = base ** (i * i) / (2 * o.PI).root()
        p = [f, -z * f]
        for j in range(2, 6):
            p.append((-z * p[-1] - p[-2]) / j)
        density.append([integer(v, Q) for v in p])
        integral.append(
            [integer(v, Q) for v in [o.cdf(z)] + [p[k] / (k + 1) for k in range(5)]]
        )
    for table in (density, integral):
        check(max(abs(x) for row in table for x in row) <= Q, "Horner coefficient")
    return tuple(np.array(t, dtype=INT).T.copy() for t in [density, integral])


def normal(z, which):
    """z in multiples of 1/Q. Read as an approximation with error 6/Q."""
    zero, one = polynomials()
    tab = zero if which == "density" else one
    w = np.minimum(abs(z), 8 * Q)
    j = w // (Q // 100)
    u = w - j * (Q // 100)
    ans = tab[5, j]
    for k in range(4, -1, -1):
        # |ans| <= 2Q, so this product fits in a signed 64-bit integer.
        ans = tab[k, j] + (u * ans) // Q
    if which == "cdf":
        ans = np.where(z < 0, Q - ans, ans)
    return np.clip(ans, 0, Q)


def slopes(a, b, c, m, n, down):
    """Affine argument coefficients. Every reported integer is checked against a box."""
    check(
        a.lo >= 6 * S // 10 and a.hi <= 4 * S and b.lo >= S // 4000 and b.hi <= 4 * S,
        "variances",
    )
    check(
        (a * b - 2 * c * c).lo >= 0
        and ((a - BOX(".00025")) * (b - BOX(".00025")) - c * c).lo > 0,
        "conditioning",
    )
    sx = a.root()
    sy = (b - c * c / a).root()
    cut = BOX(0 if down else "-.05")
    roots = (1 - (BOX(3) / 5).root(), BOX(1), 1 + (BOX(3) / 5).root())
    coeff = []
    for h in range(4):
        for d, weight in zip(roots, (5, 8, 5), strict=True):
            dx = cut + (d + 2 * h) / 80 - m
            coeff.append(
                [
                    integer(dx / sx, BIG),
                    integer((cut - n - c * dx / a) / sy, BIG),
                    integer(weight / (BOX(18) * 40 * sx), Q),
                ]
            )
    terms = [
        integer(t, BIG) for t in (1 / (10 * sx), -c / (10 * a * sy), 1 / (10 * sy))
    ]
    check(
        max(abs(x) for x in terms) < 10 * BIG
        and max(abs(t) for row in coeff for t in row[:2]) < 500 * BIG,
        "argument ranges",
    )
    return np.array(coeff, dtype=INT).T, terms


def lower(gram, state, down=False, extra=(0, 0)):
    x, y, c = gram
    check(state in (0, 1, 2), "state")
    m, n = ((0, 0), (x, c), (c, y))[state]
    m += extra[0] - x / 2
    n += extra[1] - y / 2
    flip = x.lo < y.lo
    if flip:
        x, y, m, n = y, x, n, m
    (b, d, w), (h, cross, k) = slopes(x, y, c, m, n, down)

    # A floating guess can only discard terms. Missing mass is measured afterwards.
    def indices(mu, v, edges=False):
        z = np.arange(-R, R + 1, dtype=INT)
        pick = z[abs(z * 0.1 - float(mu)) < 8 * float(v) ** 0.5 + 0.15]
        check(len(pick) > 0, "empty rectangle")
        return np.arange(pick[0], pick[-1] + 1 + int(edges), dtype=INT)

    i = indices(m, x)
    j = indices(n, y, True)
    zx = (h * i[:, None] + b[None, :]) // (BIG // Q)
    f = np.maximum(normal(zx, "density") - 6, 0)
    check(0 < w.min() and w.max() < Q // 60 and f.max() < Q // 2, "weight factors")
    outer = (w * f) // Q
    check(outer.min() >= 0 and outer.sum(axis=1).max() < 6 * Q // 100, "outer mass")
    out = np.zeros((361, 361), dtype=INT)
    for start in range(0, len(i), 40):
        zone = slice(start, start + 40)
        zy = (
            d[None, :, None] + cross * i[zone, None, None] + k * j[None, None, :]
        ) // (BIG // Q)
        cond = normal(zy, "cdf")
        mass = np.maximum(np.diff(cond, axis=2) - 12, 0)
        # One row's outer mass is below .06, and .06 Q^2 < 2^63.
        acc = (mass * outer[zone, :, None]).sum(axis=1)
        out[np.ix_(i[zone] + R, j[:-1] + R)] = acc // (Q**2 // P)
    check(0 <= out.min() and out.max() < P, "cell")
    missing = P - int(out.sum())
    check(0 <= missing <= TOL, "missing mass")
    return out.T.copy() if flip else out


def demo():
    from inputs import dataset, A, B

    g, change, _ = dataset()
    controls = []
    for day in g:
        controls.append(lower(g[day], 0, True))
    for day in A + B + (-44,):
        for state in range(3):
            controls.append(lower(g[day], state))
            if day != -44:
                for name in change:
                    controls.append(
                        lower(g[day], state, False, change[name][day][state])
                    )
    print(
        "kernels",
        len(controls),
        "maximum missing trillionths",
        max(P - int(x.sum()) for x in controls),
    )


if __name__ == "__main__":
    demo()
