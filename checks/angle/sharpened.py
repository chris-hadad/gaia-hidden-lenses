"""Additional early equality and slope controls for the close paper-error case."""

import numpy as np
from scipy.optimize import nnls
import falling
import ramps
from scale import surfaces
from rules import build
from algebra import Residual
from common import require
from projection import rounded
from profiles import Curve, MAG, K
import rising


def early_score(sky, case, mix, angle, adjust=0.0, seed_level=0.74):
    first = rising.FIRST
    st = case["pair"]["up"]
    early = sky.z <= first
    rest = ~early
    X = np.column_stack((sky.x, early))
    prof = Residual(sky.p, X)
    mod = case["law"]
    metric = case["metric"]
    t = case["tv"]
    target_state = sky.target(mod, t, t)
    base = 147 / target_state.rd * sky.curve.T
    y0, y, s, _ = sky.forward(st, mod)
    _, other, log, _ = sky.forward(case["pair"]["down"], mod)
    w = -sky.prec[metric] @ (y - base + mix * (other - base))
    crv = Curve(sky.z[early], order=12)
    s[early] = crv.evaluate(np.full(crv.n, seed_level), 0.31)[1]
    seed = s + mix * log
    q = st["levels"][sky.curve.rad[0]]
    h = 1 / np.sqrt(st["m"] * 1.295**3 + 0.00009 * 1.295**4 + q)
    K1 = K * 147 / y0.rd
    integral = np.sqrt((y[0] / K1) ** 3 / (0.295 * h))
    ya = np.r_[2 * y[0] / (3 * integral), np.tile([K1, 0.0], 6)]
    ys = MAG / (sky.curve.t[sky.curve.i[:-1]] * np.exp(s / MAG))
    ys[early] = 0
    wa = sky.prec[metric] @ ya
    vs = prof.apply(ys)[0]
    levels = np.unique(sky.z[early])
    A = -(sky.z[None, :] <= levels[:-1, None]).astype(float)
    image = prof.apply(A.T)[0]
    G = A @ image
    F = np.linalg.cholesky(0.5 * (G + G.T) + 1e-8 * np.eye(len(G)))
    trial = -prof.apply(seed)[0]
    dt = 0.0
    for j in range(6):
        raw = trial - dt * vs
        vec = np.linalg.solve(F, 1.0e-5 - A @ raw)
        v = raw + image @ nnls(F.T, vec, maxiter=5000)[0]
        if j < 5:
            dt += (
                (w - dt * wa) @ ya + v @ ys + angle * y0.t / (y0.prefix + y0.tail)
            ) / (wa @ ya + vs @ ys)
            if j == 4:
                dt += adjust
    w -= dt * wa
    iv = rounded(v, sky.x)
    # adjust both sums on one group which overlaps
    for g in sky.x.T:
        a = early & (g > 0)
        b = rest & (g > 0)
        if a.any() and b.any():
            move = iv[early].sum()
            iv[np.flatnonzero(a)[-1]] -= move
            iv[np.flatnonzero(b)[0]] += move
            break
    require(
        iv[early].sum() == 0
        and abs(iv @ sky.x.astype("int64")).sum() == 0
        and (A.astype("int64") @ iv).min() >= 0
        and np.sum(abs(iv)) < 300 * 10**9
        and w[0] < 0
        and abs(w).max() < 45,
        "early prefix",
    )
    require(np.array_equal(early, sky.z <= 0.10), "first distance")

    # for the lower proof we must replace early terms by R(hi) at the top of every bin
    def cost(u):
        return (crv.evaluate(np.full(crv.n, u), 0.31)[1] @ iv[early]) / 1e9

    slope = angle * y0.t**2 / (100 * y0.rs / y0.rd)
    return w, iv / 1e9, slope, dt, cost


def prepare(workspace, row, params):
    sky, c, tab = workspace
    require(
        (row["scope"], row["metric"], row["law"], row["tv"])
        == ("local", "paper", "scaled", None),
        "limited to the fixed target and printed errors",
    )
    pars = params["rising"]
    raw = early_score(sky, row, pars["mix"], pars["angle"])
    up = rising.upper(sky, row, **pars, early=raw)
    d = falling.bounds(sky, "scaled", params["falling"], c, tab)
    t, u, Y, logs = tab
    # Retain the prior falling score ONLY for the u >= 1.30 guard.
    guard = d["s"]
    s0 = d["upper"] / np.sqrt(guard @ c @ guard)
    centered = sky.assemble(row["pair"], "scaled", "paper", "local")[5]
    proposal = -sky.prof.apply(logs[190] + 0.04 * centered[:, 0])[0]
    v0, n = ramps.project(sky.z, sky.x, sky.p, proposal)
    v = v0 / 1.0e9
    require(not np.any(v0 @ sky.x.astype(np.int64)), "falling offsets")
    prefix = np.cumsum(v0[np.argsort(sky.z, kind="stable")])
    # Negative parts control interpolation error in S. Only complete tied prefixes matter.
    require(
        min(prefix) > -10 * 10**9 and abs(v0).sum() < 1000 * 10**9, "falling curvature"
    )
    # Build five baryon intervals. A different coefficient on the same observation is used in each.
    m, b, f, _ = surfaces("scaled")
    f = f * np.sqrt(0.28 / 0.31)
    w = d["w"]
    wm, wb = d["wd"]
    ids = np.arange(0, 251, 50)
    values = b[ids]
    L = -Y @ w
    S = logs @ v
    costs = np.array(
        [(f[:, j, None] * L - wm * (m[:, None] - 0.3)).min(axis=0) for j in ids]
    )
    slopes = np.diff(costs[:, 190]) / np.diff(values)
    P = (
        np.minimum(
            costs[:-1] - slopes[:, None] * (values[:-1, None] - 0.02244),
            costs[1:] - slopes[:, None] * (values[1:, None] - 0.02244),
        )
        + w @ t.T
        - 0.00002
    )
    require(
        (np.diff(P, axis=1) < 0).all()
        and (np.diff(S) < 0).all()
        and np.max(abs(slopes)) < 500,
        "interior partners",
    )
    ratio = np.diff(S) / np.diff(P, axis=1)
    require(ratio.min() > 0.80 and ratio.max() < 1.25, "slopes")
    rhs = np.maximum(S[None, :-1] - ratio * P[:, :-1], S[None, 1:] - ratio * P[:, 1:])
    rhs += ratio * 0.825 * L[:-1] * 1.0e-6 / (8 * (0.28 + u[:-1]) ** 2) + 0.00004
    args, terms = build(sky, c, row, up, d)
    C, U, _, misses, shift, stats = args
    require(s0 > 6 and abs(s0 - stats["guard_gaps"][3]) < 1e-10, "guard swap")
    # Only the interior test changes. The upper outer guard retains its original variance.
    a, z, h, early, gw = terms
    z[4] = v
    C = a @ np.linalg.inv(sky.prec["paper"]) @ a.T + z @ c @ z.T + h @ sky.full @ h.T
    E = np.eye(5)
    down = E[4] + ratio[:, :, None] * (E[3] + (slopes - wb)[:, None, None] * E[1])
    V = (down.reshape(-1, 5), rhs.ravel())
    require(np.all(V[0][:, 3] > 0) and shift == 0, "active cuts")
    meta = dict(
        early_effect=[raw[-1](q) for q in rising.BINS],
        fall_variation=float(np.sum(abs(v))),
        direction_constraints=n,
        prefix_floor=float(np.min(prefix) / 1.0e9),
        baryon_coefficients=slopes.tolist(),
        auxiliary_loading=(slopes - wb).tolist(),
        min_slope=float(ratio.min()),
        max_slope=float(ratio.max()),
        max_cost=max(L),
        rising=up["meta"],
        min_sd_guard_depth=min(stats["guard_gaps"]),
    )
    return (C, U, V, misses, shift, stats), (a, z, h, early, gw, guard), meta
