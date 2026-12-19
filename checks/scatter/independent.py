"""Checks with positive bin integrals and ordinary convolution, without Fourier inversion."""

import math
import numpy as np
from scipy.integrate import quad
from common import require


def density(x, sd):
    return math.sqrt(2 / math.pi) * math.exp(-0.5 * (x / sd) ** 2) / sd


def bin_laws(sd, keep, a, b, bins=40):
    """Independently integrate the folded densities and the randomized split."""
    lo = np.zeros((2, bins + 1))
    hi = np.zeros_like(lo)
    h = (b - a) / bins
    slope = (sd**-2 - 1) / 2

    def integrate(start, stop, scale, weight):
        y, e = quad(
            lambda t: density(t, scale) * weight(t),
            start,
            stop,
            epsabs=1e-14,
            epsrel=2e-13,
        )
        require(e < 2e-13 and y >= 0, "integration")
        return y / keep

    def whole(t):
        return 1.0

    for j in range(2):
        scale = (1.0, sd)[j]
        lo[j, 0] = hi[j, 0] = (
            integrate(0, math.sqrt(a), 1.0, whole)
            * ([1.0, math.exp(-slope * a) / sd][j])
        )
        lo[j, -1] = hi[j, -1] = (
            integrate(math.sqrt(b), np.inf, sd, whole)
            * ([sd * math.exp(slope * b), 1.0][j])
        )
        for k in range(bins):
            start, end = a + k * h, a + (k + 1) * h
            left_end, m, r = map(math.sqrt, [start, (start + end) / 2, end])
            lo[j, k] += integrate(left_end, m, scale, whole)
            lo[j, k + 1] += integrate(m, r, scale, whole)

            # Conditional on the original value in this interval, produce
            # one of two extra labels. Their odds are the endpoint odds.
            def left(t):
                d = t * t - end if not j else t * t - start
                return (
                    math.expm1(-slope * (t * t - end))
                    / math.expm1(slope * h)
                    * (math.exp(slope * d) if j else 1.0)
                )

            hi[j, k] += integrate(left_end, r, scale, left)
            hi[j, k + 1] += integrate(left_end, r, scale, lambda t: 1 - left(t))

    if a == 0:
        # A nonincreasing screen on the target is worst at constant retention.
        for pair in (lo, hi):
            pair[1] *= keep
    for m in (lo, hi):
        require(
            np.min(m) > 0 and np.max(abs(m.sum(axis=1) - 1)) < 2e-13, "integrated pair"
        )
    levels = (
        np.exp(-slope * np.linspace(a, b, bins + 1)) / sd * (keep if a == 0 else 1.0)
    )
    require(np.max(abs(hi[1] / hi[0] - levels)) < 1e-10, "posterior odds")
    return lo, hi


def positive(v, n):
    """Square short probability arrays. Keep absolute lattice origins."""
    require(n >= 1, "count")
    if n == 1:
        return 0, v
    off, d = positive(v, n // 2)
    q = np.convolve(d, d)
    if n % 2:
        q = np.convolve(q, v)
    ends = [np.searchsorted(np.cumsum(w), 1e-15) for w in (q, q[::-1])]
    keep = q[ends[0] : len(q) - ends[1]]
    require(abs(keep.sum() - 1) < 3e-9 and np.min(keep) >= 0, "probability budget")
    return 2 * int(off) + int(ends[0]), keep


def at_size(laws, n, level):
    i, f = positive(laws[0], n)
    k, g = positive(laws[1], n)
    j = int(np.searchsorted(np.cumsum(f), level))
    u = float((level - math.fsum(f[:j])) / f[j])
    t = i + j - k
    require(0 <= u <= 1, "threshold")
    return 0.0 if t < 0 else 1.0 if t >= len(g) else math.fsum(g[:t]) + u * g[t]


def interval(n, sd, record, bins=40):
    p = record["retention"]
    laws = bin_laws(
        sd, p, record["lower_radius"] ** 2, record["upper_radius"] ** 2, bins
    )
    lo = at_size(laws[0], n, 0.05 - 2e-6) - 2e-6
    hi = at_size(laws[1], n, 0.05 + 2e-6) + 2e-6
    require(lo <= record["upper"] and hi >= record["lower"], "different bounds")
    return [lo, min(1.0, hi)]
