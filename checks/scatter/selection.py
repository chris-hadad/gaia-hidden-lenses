"""What can be learned if normal innovations are screened before release?

No file inputs. The two density caps concern retained independent coordinates.
See SCREENING.md for the sequential extension and the distinction from row cuts.
"""

import math
import numpy as np
from scipy import fft
from scipy.special import ndtr, ndtri, erf
from scipy.optimize import brentq
from scipy.integrate import quad
from common import require


def central(a, sd=1.0):
    return erf(a / (math.sqrt(2) * sd))


def affinity(sd):
    """Integral of the lesser density, for two centered normals."""
    require(0 < sd < 1, "scale")
    slope = 0.5 * (sd**-2 - 1)
    cross = math.sqrt(-math.log(sd) / slope)
    keep = central(cross) + 2 * ndtr(-cross / sd)
    return float(cross), float(keep)


def clips(sd, keep, monotone=False):
    """Squared radii where the two likelihood plateaus begin."""
    _, shared = affinity(sd)
    require(
        (sd if monotone else shared) < keep < 1, "disjoint positive trimming required"
    )
    slope = 0.5 * (sd**-2 - 1)
    z = -math.log(sd) / slope

    def small(a):
        t = math.sqrt(a)
        return math.exp(-slope * a) / sd * central(t) + 2 * ndtr(-t / sd)

    def large(b):
        u = math.sqrt(b)
        return central(u) + sd * math.exp(slope * b) * 2 * ndtr(-u / sd)

    if monotone:
        b = brentq(lambda x: large(x) - keep, 0, 64, xtol=1e-14)
        require(b > 0 and abs(large(b) - keep) < 2e-14, "outer plateau")
        return 0.0, b
    a = brentq(lambda x: small(x) - keep, 0, z, xtol=1e-14)
    b = brentq(lambda x: large(x) - keep, z, 64, xtol=1e-14)
    require(
        0 < a < z < b and max(abs(small(a) - keep), abs(large(b) - keep)) < 2e-14,
        "plateaus",
    )
    return a, b


def lattice(sd, keep, a, b, bins, upper):
    """Lower by an actual monotone rule. Upper by providing extra label information."""
    require(0 <= a < b and bins > 1, "lattice")
    edges = np.linspace(a, b, bins + 1)
    slope = 0.5 * (sd**-2 - 1)
    target_keep = 1.0 if a == 0 else keep
    ell = np.exp(-slope * edges) / sd * (keep / target_keep)

    if upper:
        # Split each interval into endpoint labels to preserve its likelihood.
        middle = np.diff(central(np.sqrt(edges))) / keep
        target = np.diff(central(np.sqrt(edges), sd)) / target_keep
        left = (target - ell[1:] * middle) / (ell[:-1] - ell[1:])
        right = middle - left
        require(min(np.min(left), np.min(right)) >= 0, "convex splitting")
        f = np.r_[left, 0.0] + np.r_[0.0, right]
        f[0] += central(math.sqrt(a)) / keep
        f[-1] += 1 - central(math.sqrt(b)) / keep
        g = f * ell
    else:
        # Nearest level, including the clipped atoms at the two ends.
        mid = np.sqrt((edges[1:] + edges[:-1]) / 2)
        f = np.diff(np.r_[0.0, central(mid) / keep, 1.0])
        g = np.diff(np.r_[0.0, 1 - 2 * ndtr(-mid / sd) / target_keep, 1.0])
    for v in (f, g):
        require(np.min(v) > 0 and abs(np.sum(v) - 1) < 2e-13, "positive probabilities")
    return np.stack((f, g))


def sums(mass, n):
    """Polynomial powering with room for the entire support."""
    require(n > 0 and 1 <= len(mass.shape) <= 2 and np.min(mass) >= 0, "sum parameters")
    length = n * (mass.shape[-1] - 1) + 1
    size = fft.next_fast_len(length, real=True)
    a = fft.rfft(mass, size, workers=1)
    v = fft.irfft(a**n, size, workers=1)
    err = np.abs(v[..., length:]).sum() + np.abs(np.minimum(0, v)).sum()
    v = np.maximum(v[..., :length], 0)
    require(
        err < 5e-9 and np.max(np.abs(v.sum(axis=-1) - 1)) < 5e-9,
        "numerical convolution",
    )
    return v / v.sum(axis=-1, keepdims=True)


def trial(mass, n, alpha):
    f, g = sums(mass, n)
    d = np.cumsum(f)
    j = int(np.searchsorted(d, alpha))
    below = float(f[:j].sum())
    u = (alpha - below) / f[j]
    require(
        -1e-8 <= u <= 1 + 1e-8 and abs(below + f[j] * u - alpha) < 1e-11,
        "critical point",
    )
    return float(g[:j].sum() + u * g[j]), j, float(u)


def best(n, sd, keep, bins=256, monotone=False):
    """Centered target only. Arbitrary pre-screen normal locations on null."""
    _, shared = affinity(sd)
    require(0 < keep < 1 and n >= 1, "selection parameters")
    if keep <= (sd if monotone else shared):
        return dict(retention=keep, overlap=True, lower=0.05, upper=0.05)
    a, b = clips(sd, keep, monotone)
    f = lattice(sd, keep, a, b, bins, False)
    g = lattice(sd, keep, a, b, bins, True)
    # Guard alpha and numerical probability separately. Both calls use the same grid.
    lo, j, u = trial(f, n, 0.05 - 1e-6)
    hi, _, _ = trial(g, n, 0.05 + 1e-6)
    require(0 < lo <= hi <= 1 + 1e-10, "ordered bounds")
    return dict(
        retention=keep,
        overlap=False,
        lower=lo - 1e-6,
        upper=min(1.0, hi + 1e-6),
        bins=bins,
        lower_radius=math.sqrt(a),
        upper_radius=math.sqrt(b),
        threshold=j,
        tie=u,
    )


def naive(n, threshold, keep, panels=1):
    """Assigned-norm false alarms after iid central trimming of normal coordinates."""
    require(n >= 100 and 0.92 <= keep < 1 and threshold > 0, "clipping regime")
    a = ndtri(0.5 + 0.5 * keep)

    def area(t):
        if t == 0:
            return (
                n * (1 - 2 * a * math.exp(-a * a / 2) / math.sqrt(2 * math.pi) / keep)
                - threshold
            )
        root = np.sqrt(1 - 2j * t)
        psi = erf(a * root / math.sqrt(2)) / (keep * root)
        return float((np.exp(-1j * t * threshold) * psi**n).imag / t)

    # Split the near-zero lobe for oscillatory tails.
    bound = ((5 ** (-0.25) + 1 - keep) / keep) ** (n - 2)
    require(bound * 8 < 1e-7, "truncation")
    points = np.linspace(0.0, 1.0, panels * 16 + 1)
    vals = [
        quad(area, left, r, epsabs=2e-12, epsrel=1e-10, limit=200)
        for left, r in zip(points[:-1], points[1:], strict=True)
    ]
    require(sum(y for _, y in vals) < 2e-9, "quadrature")
    estimate = float(0.5 - math.fsum(x for x, _ in vals) / math.pi)
    require(-1e-8 <= estimate <= 1 + 1e-8, "clipped probability")
    return dict(
        radius=float(a),
        size=min(1.0, max(0.0, estimate)),
        variance=float(
            1 - 2 * a * math.exp(-a * a / 2) / math.sqrt(2 * math.pi) / keep
        ),
    )


def crossover(n, sd, monotone=False):
    """Numerical bracket, monotone by nesting of classes. A grid is never a sample."""
    bound = sd if monotone else affinity(sd)[1]
    lo = bound
    hi = 0.99999
    for _ in range(14):
        mid = (lo + hi) / 2
        row = best(n, sd, mid, 128, monotone)
        if row["upper"] < 0.8:
            lo = mid
        elif row["lower"] > 0.8:
            hi = mid
        else:
            break
    # Outward move to bracket the continuous optimum with a more resolved pair.
    lower = best(n, sd, max(bound, lo - 0.00001), 512, monotone)
    upper = best(n, sd, hi + 0.000001, 512, monotone)
    require(lower["upper"] < 0.8 < upper["lower"], "power threshold")
    return [lower, upper]


def shifted(n, sd, record, energy):
    """Conservative power using the fixed centered rule, including arbitrary bias direction."""
    require(energy >= 0 and not record["overlap"], "shift price")
    keep = record["retention"]
    bins = record["bins"]
    a, b = record["lower_radius"] ** 2, record["upper_radius"] ** 2
    mass = lattice(sd, keep, a, b, bins, False)[1]
    cdf = np.cumsum(sums(mass, n))
    j = record["threshold"]
    u = record["tie"]

    def success(k):
        t = j - k * bins
        return 0.0 if t < 0 else u * cdf[t] + (1 - u) * (cdf[t - 1] if t > 0 else 0.0)

    p0 = success(0)
    loss = max((p0 - success(i)) / i for i in range(1, j // bins + 2))
    # Folded Gaussian interval probability drops by at most a factor exp(-m²/2s²).
    center = 1.0 if a == 0 else central(math.sqrt(a), sd)
    if a == 0:
        keep = 1.0
    require(
        center > 1 - keep and abs(p0 - 1e-6 - record["lower"]) < 1e-8, "centered rule"
    )
    price = (loss + 2e-6) * center / (center - 1 + keep) / (2 * sd**2)
    return dict(
        price=float(price),
        energy=energy,
        power_floor=float(max(0.0, record["lower"] - energy * price)),
    )
