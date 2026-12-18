"""Dual cone of integrated shape changes after the pivot. Only integer contrasts leave a fit."""

from decimal import Decimal, localcontext
import numpy as np
from scipy.optimize import nnls

from algebra import Residual
from common import require
from projection import rounded

PIVOT = 0.20


def constraints(z):
    before, after = np.unique(z[z <= PIVOT]), np.unique(z[z > PIVOT])
    # Rows are early prefix sums then negatives of late hinge sums.
    early = (z[None, :] <= before[:, None]).astype(float)
    knots = np.r_[PIVOT, after[:-1]]
    late = -np.maximum(0.0, 1 - (knots[:, None] / z[None, :]) ** 3) / z
    late /= np.maximum(np.max(abs(late), axis=1, keepdims=True), 1.0e-9)
    return np.vstack([early, late])


def verify(z, v):
    require(
        v.dtype == np.int64 and abs(v).sum() < 1500 * 10**9 and v.sum() == 0,
        "integer scale",
    )
    sums = {20000: 0}
    for t, w in zip(z, v, strict=True):
        k = round(t * 100000)
        require(0 < k <= 233000 and t == k / 100000, "position")
        sums[k] = sums.get(k, 0) + int(w)
    balance = 0
    for t in sorted(sums):
        if t > 20000:
            break
        balance += sums[t]
        require(balance >= 0, "early prefix")
    # Sum the two parts with downward rounding, excluding the zero term at each knot.
    with localcontext() as ctx:
        ctx.prec = 50
        ctx.rounding = "ROUND_FLOOR"
        h = k = Decimal(0)
        worst = Decimal("Infinity")
        for t in sorted(sums, reverse=True):
            if t < 20000:
                break
            value = h + t**3 * k
            require(value >= 0, "late hinge")
            if value > 0:
                worst = min(value, worst)
            h += Decimal(-sums[t]) / Decimal(t)
            k += Decimal(sums[t]) / Decimal(t**4)
    return float(worst)


def project(z, x, p, raw, slack=2.0e-6):
    prof = Residual(p, x)
    A = constraints(z)
    active = []
    current = raw
    for _ in range(30):
        diff = A @ current
        diff[active] = np.inf
        bad = [j for j in np.argsort(diff)[:35] if diff[j] < 0.7 * slack]
        if not bad:
            break
        active += bad
        H = A[active]
        Y = prof.apply(H.T)[0]
        G = H @ Y
        f = np.linalg.cholesky(0.5 * (G + G.T) + 1.0e-9 * np.eye(len(H)))
        r = np.linalg.solve(f, slack - H @ raw)
        current = raw + Y @ nnls(f.T, r, maxiter=50 * len(H) + 500)[0]
    v = rounded(current, x)
    verify(z, v)
    return v, len(active)
