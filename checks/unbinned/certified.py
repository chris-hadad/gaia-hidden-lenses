"""Replay a fixed three-contrast rule. No fitted data and no optimizer."""

import json
import numpy as np
from scipy.special import ndtr
from common import HERE, regular, require
from audit3 import load_data
from experiment3 import covariance, marginal
from profiles import Curve, Law, Case, K, BAO
from trial import grid
from layers3 import separate, gain
from rule import response_vectors
from guard import guard
from free import trial, clip
from joint3 import joint
from reference import bao

F = 10**9
TARGET = 0.30
M_SIGMA = 0.00225


def signed(weights, z, falling):
    # Define exact multiples of 10^-9, with exact zero sum separately on each side.
    step = z <= 0.1
    ix = np.argsort(z, kind="stable")
    result = np.rint(weights * F).astype(np.int64)
    require(abs(result).sum() < 800 * F, "weight cap")
    if not falling:
        require(not step.any(), "rising step")
        result[np.argmax(abs(result))] -= result.sum()
    else:
        late = ix[z[ix] > 0.2][::-1]
        ratio = 0.28 * (1 + z) ** 3 + 0.00009 * (1 + z) ** 4 - 0.0013
        cum = 0.0
        for j in late:
            cum += result[j] / ratio[j]
            if cum > -100.0:
                move = int(np.ceil((cum + 100.0) * ratio[j]))
                result[j] -= move
                cum -= move / ratio[j]
        for group in (step, (~step) & (z <= 0.2)):
            ii = ix[group[ix]]
            summed = np.cumsum(result[ii])
            summed[:-1] = np.maximum(summed[:-1], 0)
            summed[-1] = 0 if np.array_equal(group, step) else -result[late].sum()
            require(summed.min() >= 0, "premature sign")
            result[ii] = np.diff(np.r_[0, summed])
        require(
            np.cumsum((result / ratio)[late]).max() < -90
            and np.cumsum(result[ix[z[ix] <= 0.2]]).min() >= 0,
            "pivot cone",
        )
    require(result[step].sum() == result.sum() == 0, "nuisance")
    return result / F


def directions(z, p, plan):
    first = plan["first"]
    full = Curve(z)
    x = full.z
    use = x > first
    t = Curve(x[use], grid())
    m, q = plan["m_rise"], np.array(plan["q"])
    ac, d, _ = t.evaluate(q, m)
    _, s, _, _ = Law(marginal(p, use), x[use]).weigh(Case())(ac, d)
    s1 = np.zeros(len(x))
    s1[use] = signed(-s, t.z, False)
    other = x <= plan["last"]
    y, h, _ = full.evaluate(np.full(full.n, plan["u"]), 0.28)
    _, v, _, _ = Law(marginal(p, other), x[other]).weigh(Case(step=1.0))(y, h[other])
    score = np.zeros(len(x))
    score[other] = -v
    s2 = signed(clip(x, score), x, True)
    return t, s1, s2


def cuts(
    z,
    p,
    plan,
    coupled=0.0,
    metric="release",
    budget=640,
    tilt=(0.11, 0.06),
    tau=M_SIGMA,
):
    c = covariance(p)
    ref = response_vectors(z)
    full = ref[0]
    t, s1, s2 = directions(z, p, plan)
    first, low, m = plan["first"], plan["threshold"], plan["m_rise"]
    require((first, low, plan["last"]) == (0.15, 0.525, 0.8), "positions")
    q, w, b = [np.array(plan[k]) for k in ("q", "ac_rise", "ac_fall")]
    wm = plan["wm"]
    require(
        w[0] < 0 and max(b) <= 0 and wm < 0 and max(abs(w)) < 25 and max(abs(b)) < 10,
        "signs",
    )
    layers = separate(t, m, q, w, s1[full.z > first], first=first)
    require(min(layers[1]) > low, "layer floor")
    cost, n = gain(*layers[1:], low=low, budget=budget)
    S = layers[0] + cost + 0.0005
    cap = (
        K
        * np.sqrt(0.31 / 0.28)
        / np.sqrt(0.31 * (1 + BAO[-1]) ** 3 + 0.00009 * (1 + BAO[-1]) ** 4 + 5)
    )
    B = np.array(bao.covariance(metric, True), float)
    require(max(full.z) < BAO[-1] and metric in ("release", "paper"), "guard support")
    # Cauchy-Schwarz protects the early guard against arbitrary cross-block noise.
    g = guard(full, c, first, low, metric=metric) / (1 + abs(coupled)) ** 0.5
    guards = [
        ndtr(1.644854 - g + 0.0001),
        ndtr(1.644854 - (t.T[-1] - cap) / B[-1, -1] ** 0.5 + 0.0001),
    ]
    theta = np.arange(1944, 2075) / 2000
    lam = S * ((theta[:-1] + theta[1:]) / 2) ** 3 / (2 * m)
    rho = np.repeat(theta, 2)[1:-1]
    h = np.repeat(lam, 2)
    require(rho.min() < np.sqrt(m / 0.31) and rho.max() > np.sqrt(m / 0.28), "cover")
    sup = S * rho - w @ t.T + h * (m / rho**2 - 0.30) + 1e-5
    X = np.column_stack((np.ones(len(h)), rho, h, np.zeros((len(h), 2))))
    P, Y, vp, vs = trial(ref, c, s2, b, wm, metric, tau)
    U = ref[1]
    require(min(np.diff(-P)) > 0 and max(np.diff(Y)) < 0, "orientation")
    slope = np.diff(Y) / np.diff(P)
    require(0.05 < slope.min() and slope.max() < 3, "direction")
    L = ref[2] @ (-b)
    pad = 1.1 * 0.75 * L[:-1] * 1e-6 / 8 / (0.28 + U[:-1]) ** 2
    value = (
        np.maximum(Y[:-1] - slope * P[:-1], Y[1:] - slope * P[1:]) + slope * pad + 1e-5
    )
    guards.extend(
        [
            ndtr(1.644854 - P[0] / np.sqrt(vp) + 0.0001),
            ndtr(1.644854 + Y[-1] / np.sqrt(vs) + 0.0001),
        ]
    )
    W = np.column_stack((np.zeros((len(slope), 3)), slope, np.ones(len(slope))))
    cal = np.array([0.0, 0.0, 1.0, wm, 0.0])
    acoustic = np.array([w, np.zeros(13), np.zeros(13), b, np.zeros(13)])
    candle = np.zeros((5, len(z)))
    candle[1] = s1
    candle[4] = s2
    C = acoustic @ B @ acoustic.T + candle @ c @ candle.T + np.outer(cal, cal) * tau**2
    if coupled:
        from experiment3 import coupling

        v = coupling(z)
        g1 = acoustic @ B[:, 0] / B[0, 0] ** 0.5
        g2 = candle @ c @ v / (v @ c @ v) ** 0.5
        H = coupled * np.outer(g1, g2)
        C += H + H.T
    answer = joint(C, (X, sup), (W, value), guards, *tilt)
    answer["lower"] -= 0.0003
    answer["outer"] = dict(
        tail=(t.T[-1] - cap) / B[-1, -1] ** 0.5 - 0.0001,
        fall_low=P[0] / np.sqrt(vp) - 0.0001,
        fall_high=-Y[-1] / np.sqrt(vs) - 0.0001,
    )
    answer.update(
        start=layers[0],
        gain=cost,
        intervals=n,
        early=g,
        counts=[len(X), len(W)],
        C=C.tolist(),
        metric=metric,
        tau=tau,
        rho=coupled,
    )
    return answer, (C, (X, sup), (W, value), guards, s1, s2)


def run():
    _, z, h, p = load_data()
    plan = json.loads(regular(HERE / "step-score.json"))
    results = {}
    for name, kwargs in [
        ("primary", {}),
        ("paper", dict(metric="paper")),
        *[(f"cross{r}", dict(coupled=r)) for r in (-0.8, -0.2, 0.2, 0.8)],
        *[
            (f"matter{tau}", dict(tau=tau))
            for tau in (0.002, 0.0024, 0.0025, 0.0026, 0.00275)
        ],
    ]:
        val, _ = cuts(z, p, plan, **kwargs)

        results[name] = val
    return results
