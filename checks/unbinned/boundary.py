"""Numerical challenge for shape supports, orthant size and guarded rejection."""

import math

from scipy.special import ndtr
from scipy.optimize import brentq
from scipy.integrate import quad
from common import require


def mass(x, y, r):
    s = math.sqrt(1 - r * r)
    return quad(
        lambda v: math.exp(-v * v / 2) * ndtr((y - r * v) / s),
        -10,
        x,
        epsabs=1e-11,
        epsrel=1e-11,
    )[0] / math.sqrt(2 * math.pi)


def maximum(a, b, r):
    # Optimize the intersection directly on its worst mean line, x+a*y=b.
    d = math.sqrt(1 - r * r)

    def objective(y):
        x = b - a * y
        return math.exp(-y * y / 2) * ndtr((x - r * y) / d) - a * math.exp(
            -x * x / 2
        ) * ndtr((y - r * x) / d)

    y = brentq(objective, -6, 7)
    return mass(b - a * y, y, r)


def direct(C, facets, base):
    def norm(x):
        return math.sqrt(x @ C @ x)

    def corr(x, y):
        return x @ C @ y / norm(x) / norm(y)

    a, b, begin, r = base
    value = mass(-begin / norm(a), -r / norm(b), corr(a, b))
    size = []
    for rows, y, other, cut, alpha, x, s in facets:
        for row, threshold, c in zip(rows, y, s, strict=True):
            m = (1 - 0.11 * 0.06) * c - threshold - alpha * cut
            size.append(
                maximum(
                    alpha * norm(other) / norm(row), m / norm(row), corr(row, other)
                )
            )
    require(max(size) < 0.05 and min(size) > 0.0499, "pair level")
    return dict(base=value, min_size=min(size), max_size=max(size), pairs=len(size))
