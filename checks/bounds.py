"""Integer enclosures for power at equal speeds. Does not draw a sample."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from functools import cache


def require(ok, why):
    if not ok:
        raise ValueError(why)


SCALE = 10**22
K = 6
GAIN = Q(529, 400)
ERR = Q(1, 25)


def ceildiv(a, b):
    return -((-a) // b)


@dataclass(frozen=True, slots=True)
class Interval:
    """Closed interval in units of 10^-22. Integer endpoints, outward rounding."""

    a: int
    b: int

    def __add__(x, y):
        return Interval(x.a + y.a, x.b + y.b)

    def __neg__(x):
        return Interval(-x.b, -x.a)

    def __sub__(x, y):
        return x + -y

    def __mul__(x, y):
        z = (x.a * y.a, x.b * y.b, x.a * y.b, x.b * y.a)
        return Interval(min(z) // SCALE, ceildiv(max(z), SCALE))

    def __truediv__(x, y):
        require(0 < y.a <= y.b, "positive denominator")
        return x * Interval(SCALE**2 // y.b, ceildiv(SCALE**2, y.a))

    def sqrt(x):
        require(x.b >= x.a, "sqrt domain")
        return Interval(isqrt(max(0, x.a) * SCALE), isqrt(max(0, x.b) * SCALE) + 1)

    def pair(x):
        return [x.a, x.b]


@cache
def exact(q):
    q = Q(q)
    return Interval(
        q.numerator * SCALE // q.denominator,
        ceildiv(q.numerator * SCALE, q.denominator),
    )


ZERO, ONE, TWO, FOUR = map(exact, (0, 1, 2, 4))


def plus(*terms):
    return sum(terms, ZERO)


def powers(x):
    row = [ONE]
    for _ in range(K):
        row.append(row[-1] * x)
    return row


def angular(i, j):
    return Q(
        factorial(2 * i) * factorial(2 * j),
        4 ** (i + j) * factorial(i) * factorial(j) * factorial(i + j),
    )


def convolution(a, b):
    """Each key (i,j) denotes powers R^(2i) T^(2j). Polynomial variable is z^2."""
    out = {}
    for i, j in a:
        poly = [Q(0)] * (i + j + 1)
        for m in range(i + 1):
            for n in range(j + 1):
                coef = comb(2 * i, 2 * m) * comb(2 * j, 2 * n)
                for u, x in enumerate(a[m, n]):
                    for v, y in enumerate(b[i - m, j - n]):
                        poly[u + v] += coef * x * y
        out[i, j] = poly
    return out


def polynomials():
    outer, added, meter = {}, {}, {}
    for i in range(K + 1):
        for j in range(K + 1 - i):
            n = i + j
            w = angular(i, j)
            outer[i, j] = [0] * i + [w * (GAIN / 2) ** n]
            added[i, j] = [
                w * comb(n, t) * angular(t, n - t) / 2**n for t in range(n + 1)
            ]
            meter[i, j] = [w * ERR ** (2 * n) / (n + 1)]
    moments = convolution(convolution(outer, added), meter)
    return [
        [
            sum((-1) ** i * comb(n, i) * moments[i, n - i][t] for i in range(n + 1))
            for t in range(n + 1)
        ]
        for n in range(K + 1)
    ]


def pi_bounds():
    """Machin formula and alternating rational series."""

    def arctan(m):
        return sum(
            ((-1) ** i) * exact_term
            for i, exact_term in enumerate(
                Q(1, (2 * i + 1) * m ** (2 * i + 1)) for i in range(20)
            )
        )

    b = 16 * arctan(5) - 4 * arctan(239)
    e = Q(16, 41 * 5**41) + Q(4, 41 * 239**41)
    return Interval(exact(b - e).a, exact(b + e).b)


def log_bound(q, n):
    """Lower bound exp(q) by a positive partial sum."""
    return sum(q**i / factorial(i) for i in range(n + 1))


def product_moments(cells):
    coef = FOUR / (pi_bounds() * exact(Q(5, 4)))
    poly = [[exact(q) for q in row] for row in polynomials()]
    h = exact(Q(3, 2))
    totals = [ZERO] * (K + 1)
    for i in range(cells):
        d = 4 * cells**2
        z = Interval((3 * i * i * SCALE) // d, ceildiv(3 * (i + 1) ** 2 * SCALE, d))
        zpow = powers(z)
        x = FOUR * (ONE - z)
        a = (x - ONE).sqrt()
        b = (x - h * h).sqrt()
        w = coef * (a - b) / x
        shift = coef * (a - h * b) / (x * x)
        d_moms = [plus(*(u * v for u, v in zip(row, zpow))) for row in poly]
        c = powers(TWO * w)
        m = powers(-shift)
        for n in range(K + 1):
            totals[n] += plus(
                *(exact(comb(n, j)) * c[j] * m[n - j] * d_moms[j] for j in range(n + 1))
            )
    moments = [v / exact(cells) for v in totals]
    mean = exact((GAIN - 1) / 16) / exact(Q(3, 4)).sqrt()
    require(moments[1].a <= mean.a <= mean.b <= moments[1].b, "projection disagreement")
    moments[0] = ONE
    moments[1] = mean
    debit = powers(exact(Q(-1, 10**12)))
    bet = powers(exact(Q(14, 100)))
    u = [
        bet[n]
        * plus(*(exact(comb(n, j)) * debit[n - j] * moments[j] for j in range(n + 1)))
        for n in range(K + 1)
    ]
    return moments, u
