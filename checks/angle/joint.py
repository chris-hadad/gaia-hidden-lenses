"""Gaussian thin-strip upper bounds for a list of varying tests."""

from math import pi
import numpy as np
from scipy.special import ndtr
from common import require


def pdf(x):
    return np.exp(-x * x / 2) / np.sqrt(2 * pi)


def moments_upper(intercept, loading):
    """Outward normal moments of the maximum including zero. Bound tails by linear growth."""
    axis = np.linspace(-8, 8, 801)
    mass = np.diff(ndtr(axis))
    first_moment = -np.diff(pdf(axis))
    lo = axis[:-1]

    def one(b, d):
        peak = np.maximum(0, np.max(b[:, None] + d[:, None] * axis, axis=0))
        c = mass - (first_moment - lo * mass) / 0.02
        v = (first_moment - lo * mass) / 0.02
        cap = max(abs(b).max(), abs(d).max())
        # Gaussian tails of 1 + |Z| and (1 + |Z|)^2 after 8 SD.
        return (
            c @ peak[:-1] + v @ peak[1:] + 1.0e-11 * (1 + cap),
            c @ peak[:-1] ** 2 + v @ peak[1:] ** 2 + 1.0e-10 * (1 + cap**2),
        )

    if loading.shape[1] == 1:
        return one(intercept, loading[:, 0])
    # Rotate for the nearly common random direction of the adjacent supporting lines.
    # Orthogonal coordinates again have normal marginals.
    _, _, vt = np.linalg.svd(loading, full_matrices=False)
    d = loading @ vt.T

    def trial(t):
        a, a2 = one(t * intercept, d[:, 0])
        b, b2 = one((1 - t) * intercept, d[:, 1])
        return a + b, (np.sqrt(a2) + np.sqrt(b2)) ** 2

    return np.min(
        [
            trial(1 - r)
            for r in (0.0002, 0.0005, 0.001, 0.003, 0.01, 0.03, 0.07, 0.15, 0.3, 0.5)
        ],
        axis=0,
    )


def close_loss(C, base, rhs, threshold, slope, idx):
    # Expand the conditional probability at the actual threshold.
    # The linear term is an expectation under the law given base==rhs.
    cov = C[np.ix_(idx, idx)]
    vec = (C @ base)[idx]
    sd = np.sqrt(base @ C @ base)
    cond = sd**2 - vec @ np.linalg.solve(cov, vec)
    require(cond > 0.3, "poor conditioning")
    loading = slope[:, idx]
    center = threshold - rhs
    rest = cov - np.outer(vec, vec) / sd**2
    mean = vec * rhs / sd**2
    one = moments_upper(center + loading @ mean, loading @ np.linalg.cholesky(rest))[0]
    two = moments_upper(center, loading @ np.linalg.cholesky(cov))[1]
    return pdf(rhs / sd) / sd * one + 0.1211 * two / cond + 1.0e-7
