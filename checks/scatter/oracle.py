"""Full-table information checks on the verified local covariance witness."""

import math
import numpy as np
from scipy import linalg as la
from scipy.optimize import brentq
from scipy.sparse import csr_matrix

from common import require
from contrast import sym, norm
import tails
from partial import weighted


def power_cap(s, m2):
    """Cauchy bound from the second moment of the full likelihood ratio."""
    delta = 1 - s * s
    price = -0.5 * m2 * math.log1p(-(delta**2))
    return min(1.0, 0.05 + math.sqrt(0.05 * 0.95 * math.expm1(price)))


def clairvoyant(g, s):
    """Simple pair, design and common mean known. Numerical comparison."""
    delta = 1 - s * s
    a = g / (1 - delta * g)
    c = brentq(
        lambda y: weighted(a, y) - 0.05,
        max(0.01, a.sum() - 4 * norm(a)),
        float(a.sum()),
    )
    p = weighted(g, c)
    require(
        abs(weighted(a, c, 27) - 0.05) < 1e-8 and abs(weighted(g, c, 27) - p) < 1e-8,
        "oracle integration",
    )
    return dict(sd=s, critical=float(c), chance=p)


def full(p, c, d):
    """Work on all measurements, even those used for the level and spline terms."""
    n = len(p)
    require(
        n <= 2884 and np.array_equal(d, d.T) and np.max(np.abs(d).sum(axis=1)) < 8.17,
        "original witness",
    )
    # The block covariance entered already contracted. Work in precision coordinates.
    a = csr_matrix(d) @ p
    tr = float(np.sum(a.diagonal()))
    m2 = n - 2 * tr + float(np.sum(np.sum(a * a.T, axis=0)))
    # Second calculation uses both orderings of square roots.
    w = la.cholesky(p)
    h = np.eye(n) - sym((w @ d) @ w.T)
    v = la.solve_triangular(la.cholesky(c, lower=True), np.eye(n), lower=True)
    inverse = np.eye(n) - sym(v @ d @ v.T)
    g = la.eigvalsh(h)
    diff = float(np.max(abs(la.eigvalsh(inverse) - g)))
    require(
        min(g) > 0
        and max(g) < 1
        and diff < 1e-8
        and abs(norm(h) ** 2 - m2) < 1e-6
        and abs(g.sum() - n + tr) < 1e-6,
        "eigenvalue checks",
    )
    # Absolute-product check on the component of the likelihood-ratio bound.
    size = norm(abs(csr_matrix(d)) @ np.abs(p))
    require(
        norm(a) < 1e4 and size < 1e4 and norm(p) < 1e5 and norm(d) < 100,
        "dot allowance",
    )
    return dict(
        mass=n - tr,
        squares=m2,
        absolute_norm=size,
        spectrum_difference=diff,
        caps=[power_cap(s, m2 + 0.01) for s in tails.SD],
        oracle=[clairvoyant(g, s) for s in tails.SD],
    )


def copy_bounds(n, m, record, reach):
    """All-split size floor with a fixed common effect, and exact Gaussian matching cost."""
    lo = record["lower"]
    hi = record["upper"]
    require(0 < lo <= hi < n, "transfer")
    c = tails.cutoff(n)
    allowed = math.ceil(n - lo)
    rho = math.sqrt(m * 1136) * 0.000005
    corrected = (math.sqrt(c) - 2 * rho) ** 2
    require(corrected > allowed + 2, "upper tail comparison")
    return dict(
        remaining=allowed,
        at_zero=tails.probability(allowed, c - 1e-7),
        after_rounding=tails.probability(allowed, corrected - 1e-7),
        match=[[n - s * s * (n - v) for v in (lo, hi)] for s in tails.SD],
        at_integer=[
            tails.probability(
                n,
                (tails.cutoff(n - math.ceil(hi)) - 1e-7) / s**2,
                reach["energy"] / s**2,
            )
            for s in tails.SD
        ],
    )
