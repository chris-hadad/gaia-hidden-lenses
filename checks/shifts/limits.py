"""Bounds for full records, independently of a chosen statistic."""

from math import cosh, exp, expm1, isfinite, log1p, sqrt
from .common import require


def cap(loss):
    require(isfinite(loss) and loss >= 0, "invalid squared Hellinger bound")
    return min(1.0, loss)


def power(loss, n, size=0.01):
    require(type(n) is int and n > 0 and 0 < size < 1, "invalid experiment")
    b = cap(loss)
    if b == 1.0:
        return 1.0
    a = n * log1p(-b)
    if exp(a) <= sqrt(size):
        return 1.0
    return min(1.0, (sqrt(size) * exp(a) + sqrt(-(1 - size) * expm1(2 * a))) ** 2)


def reflected(a, b):
    """Uniform squared Hellinger bound for two symmetric shifts of a unit Gaussian.

    Only upper norm limits are known. Drop the nonnegative excess of
    cosh(dot) above 1. This is intentionally trivial at high signal.
    """
    require(min(a, b) >= 0 and isfinite(a) and isfinite(b), "reflection")
    if max(a, b) > 4:
        return 1.0
    return cap(
        (cosh(a * a) + cosh(b * b) - 2 + 1.0e-14)
        / (2 * (exp(-a * a / 4) + exp(-b * b / 4)) ** 2)
    )
