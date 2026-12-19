"""Finite-rank and fractional variance loss. Bounds on any test in the same experiment."""

import math
from scipy.stats import chi2, ncx2
from common import require
from tails import cutoff, probability


def probability_at(r, sd, energy, c):
    return float(ncx2.cdf(c / sd**2, r, energy / sd**2))


def protected(r, sd, energy, k):
    """Null permits k units of lost variance, even spread across more coordinates."""
    require(0 <= k < r - 2 and 0 < sd < 1 and energy >= 0, "coverage parameters")
    c = cutoff(r - k)
    require(c < r - k - 2, "tail regime")
    return probability_at(r, sd, energy, c)


def ceiling(r, sd, energy, k):
    """A mixture of singular nulls and an alternative sphere. Bound center leakage."""
    n = r - k
    a, c = cutoff(n, 1e-8), cutoff(n, 0.0500001)
    require(0 < k < r - 2 and 0 < sd < 1 and energy >= 0, "sphere parameters")
    # log L(a) - log L(c), bounded using d log M(sqrt(y))/dy <= 1/(2r).
    margin = k / 2 * math.log(a / c) + (
        0.5 * (sd**-2 - 1) - 0.5 * energy / (r * sd**4)
    ) * (c - a)
    mass = probability(n, c) - probability(n, a)
    require(margin > 1e-5 and mass > 0.05000005, "annulus bound")
    upper = probability_at(r, sd, energy, c)
    require(
        abs(upper - probability(r, c / sd**2, energy / sd**2)) < 1e-9,
        "upper cross-check",
    )
    return dict(ceiling=upper, inner=a, outer=c, mass=mass, log_margin=margin)


def capacity(r, sd, energy):
    """Last integer whose whole class meets 80%, including a converse at the next integer."""
    require(protected(r, sd, energy, 0) > 0.8, "below target")
    left, right = 0, r - 10
    while right - left > 1:
        mid = (left + right) // 2
        if protected(r, sd, energy, mid) >= 0.8:
            left = mid
        else:
            right = mid
    lo = protected(r, sd, energy, left)
    hi = ceiling(r, sd, energy, right)
    c = cutoff(r - left)
    require(
        hi["ceiling"] + 1e-8 < 0.8 < lo - 1e-8
        and abs(probability(r, c / sd**2, energy / sd**2) - lo) < 1e-9
        and abs(probability(r - left, c) - 0.05) < 1e-9,
        "integer decision",
    )
    return dict(energy=energy, pass_k=left, fail_k=right, attained=lo, cutoff=c, **hi)


def scan(r, s, energy):
    tests = [0, 1, 10, 20, 40, 64, 128, 161, 200, 256, 400]
    return [
        dict(
            k=k,
            naive_size=float(chi2.cdf(cutoff(r), r - k)),
            power=protected(r, s, energy, k),
            central=protected(r, s, 0.0, k),
            cutoff=cutoff(r - k),
        )
        for k in tests
        if k < r - 5
    ]
