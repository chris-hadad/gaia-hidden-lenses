"""A decreasing-density support that needs only the two marginal density readings."""

import numpy as np
from common import require
from algebra import marginal, Residual
from projection import rounded, repair, exact_signs
from profiles import Curve
from early import TARGET_B
from scale import surfaces, target


def contrast(sky, plan):
    k = sky.z <= plan["limit"]
    x = sky.x[k]
    x = x[:, x.sum(axis=0) > 0]
    p = marginal(sky.p, k)
    t = Curve(sky.z[k], order=12)
    d = t.evaluate(np.full(t.n, plan["level"]), 0.28)[1]
    raw = -Residual(p, x).apply(d)[0]
    better, n = repair(t.z, x, p, raw, mode="width")
    s = np.zeros(len(k), np.int64)
    s[k] = rounded(better, x)
    require(not np.any(s @ sky.x.astype(np.int64)), "decreasing offset")
    a = s / 1.0e9
    exact_signs(sky.z, a)
    return a, n


def table(sky):
    curve = Curve(sky.z, order=12)
    u = np.arange(520, 1301) * 0.001
    y, d = [], []
    for level in u:
        a, s, _ = curve.evaluate(np.full(curve.n, level), 0.28)
        y.append(a + curve.T)
        d.append(s)
    return curve, u, np.array(y), np.array(d)


def bounds(sky, law, plan, c, tab, refinement=1):
    w = np.asarray(plan["weights"])
    wm, wb = plan["density"]
    require(
        w.max() <= 0 and abs(w).max() < 20 and -200 < wm < 0 and abs(wb) < 2000,
        "falling sign",
    )
    s, n = contrast(sky, plan)
    curve, u, y, d = tab
    L = -y @ w
    S = d @ s
    m, b, f, _ = surfaces(law, refinement)
    f = f * np.sqrt(0.28 / 0.31)
    # For each m, the scale is concave in b. Its minimum with a linear term is at an end.
    prices = []
    for j in (0, -1):
        z = f[:, j, None] * L - wm * (m[:, None] - 0.30) - wb * (b[j] - TARGET_B)
        prices.append(z.min(axis=0))
    P = np.minimum(*prices) + w @ (target(law) * curve.T) - 0.00002
    require(
        min(L) > 0
        and max(L) < 200
        and np.max(np.diff(P)) < 0
        and np.max(np.diff(S)) < 0,
        "two outer guards",
    )
    varS = s @ c @ s
    ratio = np.diff(S) / np.diff(P)
    require(min(ratio) > 0.01 and max(ratio) < 15, "chords")
    pad = 1.1 * 0.75 * L[:-1] * 1.0e-6 / (8 * (0.28 + u[:-1]) ** 2)
    rhs = (
        np.maximum(S[:-1] - ratio * P[:-1], S[1:] - ratio * P[1:])
        + ratio * pad
        + 0.00003
    )
    return dict(
        w=w,
        wd=np.array([wm, wb]),
        s=s,
        r=ratio,
        high=rhs,
        activity=n,
        low=P[0],
        upper=-S[-1],
        sdS=np.sqrt(varS),
        variation=abs(s).sum(),
        prices=P,
        candles=S,
    )
