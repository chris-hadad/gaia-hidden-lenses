"""Four positions. Protect a continuum of wide eccentricities with an angular weight."""

from fractions import Fraction
from functools import lru_cache
from math import pi, comb, exp, expm1, sqrt, log, ceil
from . import arc_price as a

R = Fraction
POWER = 1.15**2
MAX_W = 5 / 3
F = MAX_W * 1.9
M = pi / 16
SECOND = 0.16
CHANGE = 0.0009
MIN = 0.987
MAX = 1.001


def controls():
    def coeff(j):
        return R(comb(2 * j, j), 4**j)

    def polar(n):
        val = R(1, 4) if n % 2 else R(1)
        for k in range(2 + n % 2, n + 1, 2):
            val *= R(k, k + 1)
        return val  # omits pi for odd n

    def part(k, p):
        q = k - p
        return (
            comb(2 * k, 2 * p)
            * coeff(q)
            * sum(
                (-1) ** b
                * comb(q, b)
                * polar(k + 2 * (b + p))
                * sum(
                    R(4**j, 3**k) * comb(k, j) * coeff(p + b + j) for j in range(k + 1)
                )
                for b in range(q + 1)
            )
        )

    first = [part(1, p) for p in range(2)]
    second = [part(2, p) for p in range(3)]
    a.check(first == [R(1, 16), R(1, 8)], "first")
    c0, c1, c2 = second
    quad = c1 - R(3, 2) * c2
    cube = c0 - c1 + c2
    a.check(quad < 0 and cube > 0 and 2 * quad + 3 * cube < 0, "decreasing")
    j = sqrt(0.19)
    max_second = float(c2 / 2 + quad * 0.19 + cube * j**3)
    a.check(max_second < SECOND, "support")
    delta = a.LENGTH
    a.check(
        (1 + delta) * (1 + 4 * delta) < 1 + CHANGE
        and (1 - delta) * (1 - 4 * delta) > 1 - CHANGE,
        "direction",
    )
    r2 = ((12000 / 125000) ** 2 - (8000 / 125000) ** 2) / (2 * log(1.5))
    r3 = ((12000 / 125000) ** 3 - (8000 / 125000) ** 3) / (3 * log(1.5))
    loss = r2 / (1.28 * j)
    v = MAX_W * 0.95 * 0.58 * r3 / j**3
    a.check(a.INSIDE - loss > MIN and v < 0.0057, "orbit mask")
    return dict(
        first=list(map(str, first)),
        second=list(map(str, second)),
        m2=max_second,
        loss=loss,
        mean_edge=v,
    )


def null(row, lam):
    # Upper bound each coefficient and each excess caused by the larger hidden variance.
    z = row["drift"] * sqrt(MAX_W / M)
    A = (1 + CHANGE) * (1 + z)
    C = (1 + CHANGE) * (1 + 1 / z) * MAX_W * row["drift"] ** 2

    def rates(s):
        den = 1 - 2 * lam * s * s * MAX_W
        if den <= 0 or lam * A / den > 4:
            return None
        c = exp(lam * C / den) / sqrt(den)
        y = lam * A / den
        return c, c * y, c * (expm1(y * F) - y * F) / (F * F)

    base = rates(row["unit"])
    hid = rates(row["larger"])
    if hid is None:
        return None
    p = 0.20 * MAX + 0.00142
    u = MAX * (base[0] - 1 + base[1] * M + base[2] * SECOND)
    v = (
        (hid[0] - base[0]) * p
        + (hid[1] - base[1]) * sqrt(p * MAX * SECOND)
        + (hid[2] - base[2]) * MAX * SECOND
    )
    a.check(v >= 0, "excess")
    return 1 + (u + v) / MIN + a.PAD


def fast(row, t):
    d = row["drift"] * sqrt(MAX_W)
    a.check(2 * t * (1 + CHANGE) * (sqrt(F * POWER) + d) ** 2 < 1, "tilt")
    mean = M * POWER
    # 1 - exp(-x) >= x - x^2/2 before drift, monotone and 1-Lipschitz.
    clean = t * mean - t * t * POWER**2 * SECOND / 2
    err = t * (0.0057 * POWER + CHANGE * mean + 2 * d * sqrt(mean))
    return 1 - (a.INSIDE * clean - err) / MAX + a.PAD


@lru_cache(None)
def grid(h, sd):
    row = a.noise(h, sd)
    p = []
    for k in range(1, 301):
        t = k / 1000
        u = null(row, t)
        if u is not None:
            p.append((t, log(u)))
    q = [(j / 1000, log(fast(row, j / 1000))) for j in range(1, 119)]
    return row, p, q


def test(h, sd, n, size=0.01):
    row, p, q = grid(h, sd)
    eps = row["tv_per_sqrt_n"] * sqrt(n)
    alpha = size - eps - 4 * a.PAD
    if alpha <= 0 or not p:
        return None
    C, t, x = min(((n * y - log(alpha)) / k, k, y) for k, y in p)
    failure, s, z = min((n * y + k * C, k, y) for k, y in q)
    return dict(
        n=n,
        mean=C / n,
        cut=C,
        positive=t,
        negative=s,
        moments=[exp(x), exp(z)],
        size=eps + exp(n * x - t * C) + a.PAD,
        power=max(0.0, 1 - exp(min(0.0, failure)) - eps - a.PAD),
        tv=eps,
    )


def sufficient(h, sd, size=0.01):
    def yes(n):
        u = test(h, sd, n, size)
        return u and u["power"] >= 0.84 and u["size"] <= size

    lo, hi = 0, 800
    while hi < 50000 and not yes(hi):
        lo, hi = hi, hi * 2
    if not yes(hi):
        return None
    while hi > lo + 1:
        m = (lo + hi) // 2
        if yes(m):
            hi = m
        else:
            lo = m
    k = log(25)
    parents = ceil((hi + k + sqrt(k * k + 2 * hi * k)) / 0.8) + 1
    r = test(h, sd, hi, size)
    a.check(r["power"] * a.supply(parents, hi) > 0.8, "availability")
    return dict(package=parents, test=r)


def comparison():
    return dict(
        constants=controls(),
        rows=[
            dict(
                h=h,
                mas=s,
                at610=test(h, s, 610),
                at3536=test(h, s, 3536),
                price=sufficient(h, s),
            )
            for h in range(5, 13)
            for s in [0.01, 0.02, 0.05, 0.1, 0.2]
        ],
        trials=[
            [h, [sufficient(h, 0.05, x) for x in (0.01, 0.001, 0.0001)]]
            for h in (6, 9, 12)
        ],
    )
