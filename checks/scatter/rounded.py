"""Post-design check: a clipped score robust to both screening and deterministic rounding.

The stochastic discretization bounds probabilities. The test on the continuous
or rounded readings is deterministic and uses only a squared-norm threshold.
"""

import math
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
from common import require
from independent import density, positive
from selection import clips, central, sums


def axis(sd, p, a, b, bins, monotone, by_mass=False):
    # Squared radii a,b. The interpolation weights average to the true squared value.
    width = (b - a) / bins
    edge = np.linspace(a, b, bins + 1)
    x = np.sqrt(edge)
    law = np.zeros((2, bins + 1))
    for j, (s, retained) in enumerate([(1.0, p), (sd, 1.0 if monotone else p)]):
        v = law[j]
        below = central(x[0], s)
        above = 2 * ndtr(-x[-1] / s)
        v[0] = (below - (1 - retained if j else 0)) / retained
        v[-1] = (above - (0 if j else 1 - p)) / retained
        if by_mass:
            for k in range(bins):
                for delta in (0, 1):

                    def term(t):
                        u = (t * t - edge[k]) / width
                        return density(t, s) * (u if delta else 1 - u) / retained

                    val, err = quad(term, x[k], x[k + 1], epsabs=1e-14)
                    require(val >= 0 and err < 1e-12, "integrated weights")
                    v[k + delta] += val
        else:
            f = central(x, s)
            squares = (
                s * s * (f - x * np.sqrt(2 / math.pi) * np.exp(-0.5 * (x / s) ** 2) / s)
            )
            prob = np.diff(f) / retained
            right = (np.diff(squares) / retained - prob * edge[:-1]) / width
            v[:-1] += prob - right
            v[1:] += right
        require(np.min(v) >= 0 and abs(v.sum() - 1) < 1e-12, "clipped law")
    return law


def interval(n, s, p, mono, energy, rho, bins, direct):
    a, b = clips(s, p, mono)
    step = (b - a) / bins
    v = axis(s, p, a, b, bins, mono, direct)
    if direct:
        f, g = [positive(x, n) for x in v]
    else:
        f, g = [(0, y) for y in sums(v, n)]
    eps = 1e-5
    pad = 1e-5
    # Probability of a discretization error larger than wiggle, on either named side.
    wiggle = step * math.sqrt(n * math.log(1 / eps) / 2)
    index = int(np.searchsorted(np.cumsum(f[1]), 0.05 - eps - pad)) - 1
    j = index + f[0]
    require(index >= 0 and j > 0, "lower quantile")
    clean = n * a + j * step - wiggle
    # Round *down* to a declared threshold, with an additional .0001 squared margin.
    cut = math.floor(((math.sqrt(clean) - rho) ** 2 - 0.0001) * 1000) / 1000
    displaced = (math.sqrt(cut) - rho) ** 2
    k = math.floor((displaced - wiggle - n * a - 0.0001) / step)
    require(cut > rho * rho and 0 < k < j and clean > rho * rho, "rounding")
    h = np.cumsum(g[1])

    def success(i):
        z = k - g[0] - i * bins
        return min(1.0, float(h[min(z, len(h) - 1)])) if z >= 0 else 0.0

    base = success(0)
    diff = max((base - success(i)) / i for i in range(1, k // bins + 2))
    a0 = central(math.sqrt(a), s)
    gamma = (1.0 if mono else a0 / (a0 - 1 + p)) / (2 * s * s)
    floor = base - eps - pad - energy * (diff + 2 * pad) * gamma
    return dict(
        sd=s,
        retained=p,
        monotone=mono,
        grid=bins,
        positive_sums=direct,
        low2=a,
        high2=b,
        threshold=cut,
        nominal_index=j,
        safe_index=k,
        size=float(f[1][: index + 1].sum() + eps + pad),
        grid_tolerance=wiggle,
        base=base,
        lower=float(floor),
    )


def check(n, energy, rho):
    # Two illustrative positive cases from the original centered comparisons.
    results = []
    for p, mono in ((0.98, True), (0.99, False)):
        for bins, direct in ((128, True), (256, False), (512, False)):
            row = interval(n, 0.93, p, mono, energy, rho, bins, direct)
            require(row["size"] <= 0.05, "size")
            other = interval(n, 0.93, p, mono, energy, rho, bins, not direct)
            require(
                abs(row["lower"] - other["lower"]) < 1e-8
                and abs(row["size"] - other["size"]) < 1e-8
                and row["threshold"] == other["threshold"],
                "independent sums",
            )
            results.append(row)
    return results
