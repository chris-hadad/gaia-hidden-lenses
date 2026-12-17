"""Protected tests against both complete families, using one scalar calibration when specified."""

import numpy as np
from scipy.special import ndtr
from scipy.optimize import nnls

from algebra import Residual, basis
from common import require
from reference import bao
from profiles import Curve
from directions import prepare, prefix, rounded
from joint import joint, rectangle


def repair(z, x, p, raw, slack=0.00015, mode="A"):
    """Active constraints only. The final signed integer sums decide admissibility."""
    t = np.unique(z)
    early = t <= 0.20
    nodes = np.r_[t[early], t[~early][::-1]]
    A = 0.28 * (1 + z) ** 3 + 0.00009 * (1 + z) ** 4 - 0.0013
    if mode == "width":
        A = z
    active = set()
    score = raw.copy()
    profiled = Residual(p, x)
    for turn in range(30):
        cap = np.concatenate(prefix(z, score, mode=mode))
        bad = [
            int(i)
            for i in np.argsort(cap)[:20]
            if cap[i] < slack * 0.7 and int(i) not in active
        ]
        if not bad:
            break
        active.update(bad)
        R = np.array(
            [
                np.asarray(z <= nodes[j], float)
                if nodes[j] <= 0.2
                else -(z >= nodes[j]).astype(float) / A
                for j in sorted(active)
            ]
        )
        image = profiled.apply(R.T)[0]
        gram = R @ image
        u = np.linalg.cholesky(0.5 * (gram + gram.T) + np.eye(len(R)) * 1.0e-8)
        target = np.linalg.solve(u, slack - R @ raw)
        coef = nnls(u.T, target, maxiter=10 * len(R) + 50)[0]
        score = raw + image @ coef
    return score, len(active)


def falling_score(data, plan):
    _, c, z, g, _ = data
    law, k = prepare(data, plan["limit"], plan["mode"], plan["eps"], plan["price"])
    t = law.curve
    y, d, _ = t.evaluate(np.full(t.n, plan["level"]), 0.28)
    _, s, _, _ = law.nuisance(y, d)
    raw = -s
    mode = plan.get("condition", "A")
    fixed, active = repair(t.z, law.x, law.w, raw, mode=mode)
    unrestricted = not plan["eps"] and not plan["price"]
    center = law.x if unrestricted else np.ones((len(t.z), 1))
    v = np.zeros(len(z), np.int64)
    v[k] = rounded(fixed, center)
    e, f = prefix(t.z, v[k], mode=mode)
    sums = basis(g).astype(np.int64).T @ v
    require(v.sum() == 0 and (not unrestricted or not sums.any()), "nuisance leakage")
    require(e.min() >= 0 and f.min() > 60.0, "unprotected sign")
    info = dict(
        active=active,
        min_early=float(e.min()),
        min_late=float(f.min()),
        norm=float(abs(v).sum() / 1.0e9),
    )
    # These averages are exact rationals defined by the integer weights.
    return v / 1.0e9, float(abs(sums).sum() / 2e9), info


def panel(z):
    t = Curve(z, order=12)
    levels = np.arange(520, 1301) / 1000
    ac, sn = [], []
    for u in levels:
        a, b, _ = t.evaluate(np.full(t.n, u), 0.28)
        ac.append(a + t.T)
        sn.append(b)
    return t, levels, np.array(ac), np.array(sn)


def falling_rows(plan, ref, s, c, exposure, epsilon, tau):
    t, u, y, v = ref
    w = np.array(plan["w"])
    wm = plan["wm"]
    require(w.max() <= 0 and w.min() > -50 and -1500 < wm < 0, "decreasing signs")
    L = y @ (-w)
    m = np.clip((np.sqrt(0.28) * L / (-2 * wm)) ** (2 / 3), 0.28, 0.31)
    P = w @ t.T + np.sqrt(0.28 / m) * L - wm * (m - 0.30)
    shift = 4 * exposure * epsilon
    S = v @ s + shift
    varP = (
        w @ np.array(bao.covariance("release", True), float) @ w + (wm * 0.00225) ** 2
    )
    varS = s @ c @ s + (exposure * tau) ** 2
    require(np.diff(P).max() < 0 and np.diff(S).max() < 0, "orientation")
    r = np.diff(S) / np.diff(P)
    require(r.min() > 0.02 and r.max() < 8, "slope")
    pad = 1.1 * 0.75 * L[:-1] * 1.0e-6 / (8 * (0.28 + u[:-1]) ** 2)
    high = np.maximum(S[:-1] - r * P[:-1], S[1:] - r * P[1:]) + r * pad + 0.00002
    margin = -high / np.sqrt(varS + r**2 * varP)
    return (
        w,
        wm,
        r,
        high,
        varP,
        varS,
        shift,
        dict(
            low=P[0] / np.sqrt(varP),
            high=-S[-1] / np.sqrt(varS),
            worst=margin.min(),
            r_min=r.min(),
            r_max=r.max(),
        ),
    )


def assemble(data, rise, s, exposure, fallref, plan, eps=None, tau=None):
    _, c, z, g, _ = data
    v, w, h, b, rho, lam, sup, upinfo = rise
    if eps is None:
        eps = plan["eps"]
    if tau is None:
        tau = plan["price"]
    require(not (eps and tau), "one price law")
    a, wm, r, value, vp, vs, shift, downinfo = falling_rows(
        plan, fallref, s, c, exposure, eps, tau
    )
    guards = [
        ndtr(1.644854 - q + 0.0001)
        for q in [upinfo["early"], upinfo["upper"], downinfo["low"], downinfo["high"]]
    ]
    up = np.column_stack([np.ones(len(rho)), rho, lam, np.zeros((len(rho), 2))])
    down = np.column_stack([np.zeros((len(r), 3)), r, np.ones(len(r))])
    ac = np.array([w, np.zeros(13), np.zeros(13), a, np.zeros(13)])
    cal = np.array([0.0, 0.0, 1.0, wm, 0.0])
    candle = np.zeros((5, len(c)))
    candle[1] = v
    candle[4] = s
    C = (
        ac @ np.array(bao.covariance("release", True), float) @ ac.T
        + candle @ c @ candle.T
        + np.outer(cal, cal) * 0.00225**2
    )
    C[4, 4] += (tau * exposure) ** 2
    require(abs(C[3, 3] - vp) + abs(C[4, 4] - vs) < 1.0e-8, "noise")
    return C, (up, sup), (down, value), guards, shift, downinfo


def power(args, tilt=(0.115, 0.045)):
    C, up, down, guards, shift, info = args
    result = joint(C, up, down, guards, *tilt, local=True)
    if shift:
        # The whole event is convex, hence its Gaussian probability is log concave along this segment.
        (a, b, cp, cq), _ = joint(C, up, down, guards, *tilt, verbose=True)
        high = rectangle(
            (shift * a[-1] - cp) / np.sqrt(a @ C @ a),
            (shift * b[-1] - cq) / np.sqrt(b @ C @ b),
            result["rotated"],
        )
        result["opposite"] = high
        opposite = joint(C, up, down, guards, *tilt, local=False)
        result["opposite_loss"] = opposite["lost"]
        result["lower"] = min(
            result["lower"], high - sum(opposite["lost"]) - sum(guards)
        )
    result["lower"] -= 0.0003
    return result
