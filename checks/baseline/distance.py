"""Power ceiling from a bound on squared Hellinger loss."""

from math import exp, expm1, isfinite, log1p, sqrt
from .common import require


def ceiling(h2, n, alpha=0.01):
    require(
        isfinite(h2) and h2 >= 0 and type(n) is int and n > 0 and 0 < alpha < 1,
        "affinity",
    )
    if h2 >= 1:
        return 1.0
    loga = n * log1p(-h2)
    a = exp(loga)
    if a <= sqrt(alpha):
        return 1.0
    return min(1.0, (a * sqrt(alpha) + sqrt(-(1 - alpha) * expm1(2 * loga))) ** 2)
