"""Build hypothetical score proposals. Report aggregates only."""

import numpy as np
from common import require
from algebra import basis, marginal
from profiles import Curve, BAO, K, MAG
from reference import bao
from comparison import Experiment, Case
from layers import separate, first_cell


def rounded(score, x, unit=10**9):
    v = np.rint(score * unit).astype(np.int64)
    for col in x.T:
        k = np.argmax(np.where(col, abs(score), -1.0))
        v[k] -= v[col > 0].sum()
    require(
        abs(v).sum() < 2000 * unit and not np.any(x.astype(np.int64).T @ v), "centering"
    )
    return v


def first_guard(z, g, c, first, low, start=0.0, band=0.07):
    # Couple only early and late measurements with a common survey label.
    t = Curve(z)
    early = (z > start) & (z <= first)
    mid = (z > 0.51 - band) & (z <= 0.51 + band)
    raw = np.zeros(len(z))
    for k in np.unique(g):
        a = (g == k) & early
        b = (g == k) & mid
        if a.any() and b.any():
            raw[a] = b.sum() / (a.sum() + b.sum())
            raw[b] = -a.sum() / (a.sum() + b.sum())
    require(raw.max() > 0, "guard support")
    signed = rounded(raw, basis(g))
    require(signed[early].min() >= 0 and signed[mid].max() <= 0, "guard direction")
    s = signed / signed[early].sum()
    u = np.maximum(s, 0.0)
    v = np.maximum(-s, 0.0)
    _, d, _ = t.evaluate(np.full(t.n, low), 0.31)
    A = t.T[1] + (z - 0.51) * t.T[2]
    lower = u @ d - MAG * v[mid] @ np.log(A[mid] / (K * t.t[t.i[mid]]))
    w = MAG * np.array(
        [np.sum(v[mid] / A[mid]), np.sum(((z[mid] - 0.51) * v[mid]) / A[mid])]
    )
    va = s @ c @ s + w @ np.array(bao.covariance("release", True), float)[1:3, 1:3] @ w
    return lower / np.sqrt(va), s, w


def trial_shift(t, q, m, y, d):
    # Differentiate with respect to an additive perturbation of I at the first join.
    # Rebuild the first cumulative acoustic distance in the unscaled convention.
    ac = np.tile([K, 0.0], 6)
    h = 1 / np.sqrt(m * (1 + 0.295) ** 3 + 0.00009 * (1 + 0.295) ** 4 + q[t.rad[0]])
    vol = y[0] + t.T[0]
    r = np.sqrt((vol / K) ** 3 / (0.295 * h))
    return np.r_[2 * vol / (3 * r), ac], MAG / (t.t[t.i] * np.exp(d / MAG))


def rising_score(data, plan, low, budget):
    p, c, z, g, ids = data
    k = z > plan["first"]
    model = Experiment(marginal(p, k), c[np.ix_(k, k)], z[k], g[k], ids[k], Case())
    t = model.curve
    q = np.array(plan["q"])
    m = plan["m"]
    y, d, _ = t.evaluate(q, m)
    rival = plan["blend"]
    mi = rival["weight"]
    a0, d0, _ = t.evaluate(np.array(rival["levels"]), rival["m"])
    y = y + mi * a0
    d = d + mi * d0
    a, s, _, _ = model.nuisance(y, d)
    w = -a.copy()
    v = np.zeros(len(z))
    # Small movement against a longer first integral, on every later measurement.
    # The level remains fixed on the late side of the join.
    delta = plan.get("direction", 0.0)
    ys = trial_shift(t, q, m, *t.evaluate(q, m)[:2])
    a1, s3, _, _ = model.nuisance(*ys)
    w = w - delta * a1
    v[k] = rounded(-s - delta * s3, model.x) * 1.0e-9
    require(w[0] < 0 and abs(w).max() < 35 and z.max() < BAO[-1], "guard")
    reference = separate(t, m, q, w, v[k], first=plan["first"])[0]
    edges = [low, *plan["bins"], 5.0]
    require(np.diff(edges).min() > 0, "ordered cover")
    values = []
    n = 0
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        initial = min((left + right) / 2, max(0.76, left))
        args = separate(
            t, m, q, w, v[k], first=plan["first"], initial=initial, floor=initial
        )
        inc, count = first_cell(*args[1:], left, right, budget=budget)
        values.append(float(args[0] + inc))
        n += count
    cost = max(values) - reference
    bonus = dict(supports=values)
    S = reference + cost + 0.0005
    guard, h, b = first_guard(z, g, c, plan["first"], low)
    ac = np.array(bao.covariance("release", True), float)
    theta = np.arange(1944, 2075) / 2000
    require(
        theta.min() < np.sqrt(m / 0.31) and theta.max() > np.sqrt(m / 0.28), "cover"
    )
    require(S > 0, "positive bound")
    slopes = S * ((theta[1:] + theta[:-1]) / 2) ** 3 / (2 * m)
    rho = np.repeat(theta, 2)[1:-1]
    lam = np.repeat(slopes, 2)
    bound = S * rho - w @ t.T + lam * (m / rho**2 - 0.30) + 0.00001
    margin = (
        -bound / np.sqrt(w @ ac @ w + rho**2 * (v @ c @ v) + (0.00225 * lam) ** 2)
    ).min()
    cap = (
        K
        * np.sqrt(0.31 / 0.28)
        / np.sqrt(0.31 * (1 + BAO[-1]) ** 3 + 0.00009 * (1 + BAO[-1]) ** 4 + 5)
    )
    info = dict(
        initial=reference,
        **bonus,
        cost=cost,
        intervals=n,
        early=guard,
        upper=(t.T[-1] - cap) / ac[-1, -1] ** 0.5,
        margin=margin,
        norm=abs(v).sum(),
    )
    return v, w, h, b, rho, lam, bound, info


def prefix(z, v, pivot=0.20, mode="A"):
    order = np.argsort(z, kind="stable")
    x, j = np.unique(z[order], return_index=True)
    Y = np.add.reduceat(v[order], j, axis=0)
    early = x <= pivot
    A = 0.28 * (1 + x) ** 3 + 0.00009 * (1 + x) ** 4 - 0.0013
    if mode == "width":
        A = x
    return np.cumsum(Y[early]), -np.cumsum((Y / A)[~early][::-1])


def prepare(data, limit, mode="survey", eps=0.0, price=0.0):
    p, c, z, g, ids = data
    k = z <= limit
    k_p = marginal(p, k)
    return Experiment(
        k_p,
        c[np.ix_(k, k)],
        z[k],
        g[k],
        ids[k],
        Case(offsets=mode, radius=eps, price=price),
    ), k
