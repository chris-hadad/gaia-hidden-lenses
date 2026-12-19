"""Which changes in the noise can a norm see? Only synthetic changes of the law."""

import math
import numpy as np
from scipy import linalg as la
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import xlogy
from scipy.stats import chi2

from contrast import norm, sym
from common import require
from tails import cutoff, SD, check, reserve


def weighted(w, c, panels=12):
    """Numerical lower CDF of a central weighted sum by characteristic inversion."""
    w = np.asarray(w, float)
    require(min(w) > 0 and c > 0 and len(w) >= 20, "positive weights")
    # Product bound using the first k in descending order (any chosen k suffices).
    ordered = np.sort(w)[::-1]
    choices = np.arange(12, len(w) + 1)
    limits = (2e12 / choices) ** (2 / choices) / (2 * ordered[choices - 1])
    stop = float(limits.min())
    require(stop < 10, "Fourier tail")

    def integrand(t):
        if t == 0:
            return float(w.sum() - c)
        v = 2 * t * w
        phase = 0.5 * np.arctan(v).sum() - c * t
        return math.exp(-0.25 * np.log1p(v * v).sum()) * math.sin(phase) / t

    x = np.linspace(0, stop, panels + 1)
    a = [
        quad(integrand, u, v, epsabs=1e-12, epsrel=1e-10, limit=300)
        for u, v in zip(x[:-1], x[1:], strict=True)
    ]
    val = 0.5 - math.fsum(s for s, _ in a) / math.pi
    require(-1e-8 < val < 1 + 1e-8 and sum(e for _, e in a) < 1e-8, "inversion")
    return max(0.0, min(1.0, val))


def cap(sd, mass):
    """Data processing of Gaussian KL at a single size-.05 decision."""
    require(0 < sd < 1 and mass >= 0, "mass")
    kl = 0.5 * mass * (sd**2 - 1 - 2 * math.log(sd))

    def gap(p):
        return xlogy(p, p / 0.05) + xlogy(1 - p, (1 - p) / 0.95) - kl

    return 1.0 if gap(1.0) <= 0 else float(brentq(gap, 0.05, 1.0))


def partial_spectra(p, c, r, b, d, rank):
    """Variance removed by attenuating D or C-D in the whitened experiment."""
    t = sym((b @ d) @ b.T)
    local = la.eigvalsh(t)
    # Independent trace and second moment via R. Verify the entire whitening.
    rd = r @ d
    overlap = float(rd.trace())
    squares = float(np.sum(rd * rd.T))
    require(
        len(b) == rank
        and norm(b @ c @ b.T - np.eye(rank)) < 1e-8
        and abs(sum(local) - overlap) < 1e-6
        and abs(local @ local - squares) < 1e-6
        and min(local) > 0
        and max(local) < 1,
        "discrepancy spectrum",
    )
    q = cutoff(rank)
    full = len(p) - float(np.sum(np.sum(p * d, axis=0)))
    require(rank - overlap - 0.001 <= full <= len(p), "full mass")
    test = dict(full_shared=full, full_upper=[cap(s, full + 0.001) for s in SD])
    for label, vals in (("local", local), ("shared", 1 - local)):
        cases = []
        for s in SD:
            weights = 1 - (1 - s * s) * vals
            prob = weighted(weights, q)
            finer = weighted(weights, q, 23)
            require(abs(prob - finer) < 1e-8, "inversion stability")
            cases.append(dict(sd=s, probability=prob))
        test[label] = dict(
            mass=float(vals.sum()),
            square_mass=float(vals @ vals),
            min=float(vals.min()),
            max=float(vals.max()),
            cases=cases,
        )
    # Fixed common vector at zero. This is a different conditional experiment.
    fixed = weighted(local, q)
    require(abs(fixed - weighted(local, q, 25)) < 1e-8, "fixed sensitivity")
    test["fixed_at_zero"] = fixed
    return test


def consequences(rank, trace):
    """Compare feasible splits, clipping of the variance and one protected direction."""
    require(0 <= trace["lower"] <= trace["upper"] < rank, "trace interval")
    cases = []
    c = cutoff(rank)
    for s in SD:
        mass = trace["lower"]
        scale = 1 - (1 - s * s) * mass / rank
        k = math.ceil(trace["upper"])
        require(c <= rank * scale - 2, "mean regime")
        row = dict(
            sd=s,
            affected_one=check(1, s),
            shared_uniform_floor=float(chi2.cdf(c / scale, rank)),
            shared_adverse_ceiling=cap(s, trace["upper"]),
            effective_for_ceiling=k,
            protect_twelve=reserve(rank, s, 12),
            double_one=reserve(rank, s, 1, 2.0),
            rank40_oracle=check(40, s),
        )
        if c <= rank - (1 - s * s) * k - 2:
            # A split exists with shared mass <= k. Extreme coefficients concentrate
            # the possible attenuation, with each affected variance bounded below by s².
            row["adverse_norm_ceiling"] = reserve(rank, s, rank - k)
            require(
                abs(
                    row["adverse_norm_ceiling"]
                    - weighted(np.r_[np.ones(rank - k), np.full(k, s * s)], c)
                )
                < 1e-8,
                "attenuation ceiling",
            )
        cases.append(row)
    return cases


def matched(q, whiten, s=0.93, inflated=2.0):
    """Two original covariances with equal norm laws and different q variances.

    Coordinates in this fixture have unit reference covariance.
    """
    u = q / norm(q)
    a = whiten.T @ (whiten @ u)
    b = u - a
    n = len(u)
    require(
        norm(whiten @ whiten.T - np.eye(len(whiten))) < 1e-9
        and 2 <= len(whiten) <= n - 2,
        "row space",
    )

    def rotate(p, v):
        if norm(v) < 1e-12:
            return np.zeros(n)
        z = p - np.outer(v, v) / (v @ v)
        t = z[:, np.argmax(z.diagonal())]
        return t * norm(v) / norm(t)

    w = whiten.T @ whiten
    other = rotate(w, a) + rotate(np.eye(n) - w, b)

    def make(t):
        h = s * s * np.eye(n) + (inflated - s * s) * np.outer(t, t)
        return float(u @ h @ u), la.eigvalsh(whiten @ h @ whiten.T)

    x, f = make(u)
    y, g = make(other)
    require(
        abs(x - inflated) < 1e-8 and abs(y - s * s) < 1e-8 and norm(f - g) < 1e-8,
        "paired witness",
    )
    return x, y
