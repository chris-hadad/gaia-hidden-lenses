"""Find feasible scores for the unbounded step. The joins are at fixed redshifts."""

import numpy as np
from reference import bao


def clip(z, s):
    # Project the cumulative coefficients on the required sign cone.
    idx = np.argsort(z, kind="stable")
    x = z[idx]
    y = s[idx]
    for g in [x <= 0.1, (x > 0.1) & (x <= 0.2)]:
        t = y[g].cumsum()
        t = np.maximum(t, 0)
        if not np.any(x[g] > 0.1):
            t[-1] = 0.0
        y[g] = np.diff(np.r_[0, t])
    g = x > 0.2
    v = 0.28 * (1 + x[g]) ** 3 + 0.00009 * (1 + x[g]) ** 4 - 0.0013
    t = (y[g] / v)[::-1].cumsum()
    y[g] = np.diff(np.r_[0, np.minimum(t, 0.0)])[::-1] * v
    # Transfer the correction to a positive prefix just before the pivot.
    y[np.flatnonzero((x > 0.1) & (x <= 0.2))[-1]] -= y.sum()
    return y[np.argsort(idx)]


def trial(ref, c, s, w, wm, metric="release", tau=0.00225):
    t, U, ac, sn = ref
    b = np.array(bao.covariance(metric, True), float)
    L = ac @ (-w)
    m = np.clip((np.sqrt(0.28) * L / (-2 * wm)) ** (2 / 3), 0.28, 0.31)
    P = w @ t.T + np.sqrt(0.28 / m) * L - wm * (m - 0.30)
    S = sn @ s
    vp = w @ b @ w + (tau * wm) ** 2
    vs = s @ c @ s
    return P, S, vp, vs
