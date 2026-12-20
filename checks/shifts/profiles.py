"""Motion of the strongest peak of two blurred absorption lines in km/s."""

import numpy as np
from .common import require


def kappa(q):
    return q / (1 + q) - q**4 / (1 + q**4)


def inverse(k, twin=False):
    """Invert either branch by bracketed monotonicity."""
    k = np.asarray(k)
    a, b = (0.7, 1.0) if twin else (0.0, 0.45)
    lo = np.full_like(k, a, dtype=float)
    hi = np.full_like(k, b, dtype=float)
    require(np.all((k >= 0) & (k <= kappa(a if twin else b))), "mass branch")
    for _ in range(43):
        q = (lo + hi) / 2
        below = kappa(q) > k if twin else kappa(q) < k
        lo = np.where(below, q, lo)
        hi = np.where(below, hi, q)
    return np.where(k == 0, b if twin else a, (lo + hi) / 2)


def fraction(d, ratio, sigma, steps=36):
    """Strong-peak position as a fraction from component 1 to 2.

    Equal component and template sigma after blurring. If the two global
    maxima tie, report the one nearest component 1. The component with
    larger absorption area has label 1. Interchange externally if needed.
    """
    require(0 < sigma and np.all((ratio > 0) & (ratio <= 1)), "invalid profile")
    k = (d / (2 * sigma)) ** 2
    lo = np.zeros_like(k)
    hi = lo + 0.5
    for _ in range(steps):
        w = (hi + lo) * 0.5
        first = (1 - w) * ratio * np.exp(k * (2 * w - 1)) > w
        lo, hi = np.where(first, w, lo), np.where(first, hi, w)
    return np.where((ratio == 1) & (k <= 2), 0.5, (hi + lo) * 0.5)


def peak(v, q, sigma, power, differential, steps=36):
    """v = v_primary - v_secondary, differential = extra shift on secondary."""
    d = differential - v
    return v * q / (1 + q) + d * fraction(d, q**power, sigma, steps)
