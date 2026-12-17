"""Deterministic high-precision integrals and normal probabilities. See ACCURACY.md."""

from decimal import Decimal as D, getcontext
from fractions import Fraction
from functools import lru_cache
from math import ceil, cos, pi

getcontext().prec = 65
ZERO, ONE = D(0), D(1)
TWO = D(2)
M0, R = D(".3"), D(".00009")
K = D("299792.458") / (70 * 147)
X = tuple(map(D, ("1.510", "1.706", "1.934", "2.321", "2.484", "3.330")))
BGS = D("1.295")
N = 24
END = D("3.4")
Z95 = D("1.6448536269514727148638489079916321360831957442753")
Z80 = D("0.8416212335729142051787061213632481006262975340089")
NEED = Z95 + Z80


def require(test, msg):
    if not test:
        raise ValueError(msg)


def dec(x):
    """The string form of a proposed witness or statistic defines its exact decimal."""
    return x if isinstance(x, D) else D(str(x))


def base(x, m):
    return x**3 * (m + R * x)


def qt(x):
    return D(".69991") * (-D("2.7") * x.ln() + D("3.6") * (1 - 1 / x)).exp()


def target_h(x):
    return 1 / (base(x, M0) + qt(x)).sqrt()


def constant_h(x, m, c):
    return 1 / (base(x, m) + c).sqrt()


def rule():
    # Newton only proposes a rule. Certify moments independently with exact fractions.
    def legendre(t):
        a, b = ONE, t
        for i in range(2, N + 1):
            a, b = b, ((2 * i - 1) * t * b - (i - 1) * a) / i
        return b, N * (a - t * b) / (1 - t * t)

    rows = []
    for j in range(N // 2):
        u = D(str(cos(pi * (j + 0.75) / (N + 0.5))))
        for _ in range(10):
            p, dp = legendre(u)
            u -= p / dp
        w = 1 / ((1 - u * u) * legendre(u)[1] ** 2)
        require(0 < u < 1 and w > 0, "positive quadrature")
        rows.extend([(-u, w), (u, w)])
    return tuple(rows)


RULE = rule()


def moments():
    uv = [(Fraction(x), Fraction(w)) for x, w in RULE]
    worst = max(
        abs(sum(w * x**k for x, w in uv) - Fraction((k + 1) % 2, k + 1))
        for k in range(2 * N)
    )
    require(worst < Fraction(1, 10**58), "quadrature moment")
    return float(worst)


@lru_cache(maxsize=90)
def nodes(a, b):
    require(ONE <= a < b <= END, "cell")
    n = ceil((b - a) * 40)
    width = (b - a) / n
    return tuple(
        (a + (j + (1 + u) / 2) * width, w * width) for j in range(n) for u, w in RULE
    )


def integrate(fn, a, b):
    if a == b:
        return ZERO
    return sum(w * fn(x) for x, w in nodes(a, b))


@lru_cache(maxsize=256)
def target_integral(a, b):
    return integrate(target_h, a, b)


@lru_cache(maxsize=3200)
def F(a, b, m, c, power=1):
    """Integral of h^power for constant c. Power 3 gives -2 dF/dc."""
    require(0 <= c <= 1000 and 0 <= m <= 1 and power in (1, 3), "bound")
    return integrate(lambda x: constant_h(x, m, c) ** power, a, b)


def cdf(x):
    # Integrated power series of exp(-u^2/2). Truncation and constants in ACCURACY.md.
    x = dec(x)
    if x < -12:
        return ZERO
    if x > 12:
        return ONE
    p = D("3.1415926535897932384626433832795028841971693993751058209749445923")
    v = term = x
    for j in range(1, 361):
        term *= -x * x / (2 * j)
        v += term / (2 * j + 1)
    return ONE / 2 + v / (2 * p).sqrt()


def ratio_extra(x, dist, h):
    """D_V/r_d, with dist and h in reference units."""
    from_zero = (x - 1) * dist * dist * h
    return K * (from_zero.ln() / 3).exp() if from_zero else ZERO


def dot(u, v):
    return sum((dec(a) * dec(b) for a, b in zip(u, v, strict=True)), ZERO)


def normal_check():
    for z, p in ((Z95, D(".95")), (Z80, D(".8"))):
        require(
            cdf(z - D("1e-28")) < p - D("1e-30") < p + D("1e-30") < cdf(z + D("1e-28")),
            "normal quantile",
        )
    return str(NEED)
