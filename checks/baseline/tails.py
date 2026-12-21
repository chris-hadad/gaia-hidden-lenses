"""Sharper charge for the one common law that gives both the tilt and the variance."""

from math import pi, log, sqrt, exp, ceil
import numpy as np
from .common import pack, require, sha
from .extra_charge import tighten
from .risk import maximize, CUSHION, certify

THETA = np.array([0.001, 0.0025, 0.005])
DELTA = 5.0e-7
RATIO = 0.75


def coupling(table, scores, n, cert):
    """One upper bound per tilted expectation E[exp(tS) (1-b S^2)]."""
    t = np.array(cert["tilts"])
    x = scores[:, None] * (1 - 2 * cert["arm"])
    a = cert["cap"]
    m = table.sum(axis=2) / n
    eps = cert["epsilon"]
    require(
        eps == sqrt(-log(DELTA) / (2 * n)) + 3.0e-8 and a > 0 and cert["local"] == 1.0,
        "charge",
    )
    f = (
        (np.exp(x * t))[:, None, :] * (1 - THETA[None, :, None] * x[:, None, :] ** 2)
    ).reshape(len(x), -1)
    require(f.min() > 0, "positive transform")
    wf = np.ptp(f, axis=0)
    sq = (f - 1) ** 2
    high = sq.max(axis=0)
    _, mu, _, raw, _ = maximize(table @ sq / n, m, high, np.zeros(f.shape[1]), eps, a)
    second = raw + (high + mu) * eps + CUSHION + 3.0e-8 * wf**2
    require(second.min() >= 0, "variance limit")
    H = -log(DELTA) / n
    noise = np.sqrt(2 * H * second) + 2 * wf * H / 3 + wf * 3.0e-8
    cost = table @ f / n
    center = cost[:, 0].sum(axis=0) / m[:, 0].sum()
    _, lam, _, z, _ = maximize(cost, m, wf, center, eps, a)
    adjusted = z + noise + eps * lam
    lo, hi = cert["mass"]
    upper = center + adjusted / np.where(adjusted < 0, hi, lo) + CUSHION
    require(np.all(upper >= f.min(axis=0)), "upper limit")
    return dict(
        theta=THETA.tolist(),
        upper=upper.reshape(-1, len(t)).tolist(),
        dual=lam.tolist(),
        square_dual=mu.tolist(),
        second=second.tolist(),
        noise=noise.tolist(),
    )


def prepare(data, scores, n, key, refine, ordinary, tilts):
    require(np.array_equal(tilts, np.sort(tilts)) and len(tilts) == 16, "directions")
    require(
        data.shape[0] == 2 and not (ordinary and refine) and np.max(abs(scores)) <= 4.5,
        "prices",
    )
    identity = sha(pack([key, refine, ordinary, scores.tolist()]))
    results = []
    for side, table in enumerate(data):
        cert = certify(
            table,
            scores,
            n,
            np.asarray(tilts),
            DELTA,
            p=0.0 if ordinary else 0.2,
            arm=side,
            rule=identity,
        )
        if refine:
            cert = tighten(table, n, scores, cert, DELTA)
            cert["joint"] = coupling(table, scores, n, cert)
        results.append(cert)
    return results


def prefactors(t, variance, R, n, tau, steps):
    """Log-convex upper sum including its tail. Do not cap at 1 before interpolation."""
    f = np.arange(steps) * (pi / (R * steps))
    a = 2 * n * np.sin(0.5 * R * f) ** 2 / R**2
    H = np.exp(-0.5 * (tau * f) ** 2) / np.sqrt(t[:, None] ** 2 + f**2)
    ans = np.array(
        [(H * np.exp(-a * v[:, None])).sum(axis=1) / (R * steps) for v in variance]
    )
    q = (tau * pi / R) ** 2
    return ans + exp(-0.5 * q) / (pi * q) + CUSHION


def envelope(row, n, steps, ratio=RATIO):
    t = np.asarray(row["tilts"])
    R = row["width"]
    tau = ratio * R
    M = np.asarray(row["M"])
    v = np.asarray(row["v"])
    bounds = np.asarray(row["upper"]).reshape(-1, 5)
    c = np.maximum(bounds[:, 2], bounds[:, 3]) / (-bounds[:, 1])
    vmax = R * R / 4
    require(
        np.all(np.isfinite(M))
        and np.all(M > 0)
        and np.all(v >= 0)
        and np.all(v <= vmax)
        and n >= 1
        and steps > 0
        and ratio > 0
        and np.all(c >= 0),
        "variance",
    )
    constant = n * np.log(M)
    if "joint" in row:
        k = row["joint"]
        beta = np.asarray(k["theta"])[:, None]
        top = np.asarray(k["upper"])
        require(
            np.array_equal(beta[:, 0], THETA) and np.min(top) > 0, "auxiliary moment"
        )
        # Use either no coupling or one auxiliary upper bound at a time.
        cap_mu = np.minimum(c**2, 4.5**2)
        require(np.min(1 - beta * (vmax + cap_mu)) > 0, "denominator")
        turn = np.clip((1 - top / M) / beta - cap_mu, v, vmax)
        spectrum = np.vstack([v, turn])
    else:
        spectrum = v[None, :]
    q = prefactors(t, spectrum, R, n, tau, steps)
    ordinary = constant + np.log(np.minimum(1.0, q[0]))
    choice = ordinary[None, :]
    if "joint" in row:
        left = np.minimum(M, top / (1 - beta * (v + cap_mu)))
        right = np.minimum(M, top / (1 - beta * (turn + cap_mu)))
        first = n * np.log(left) + np.log(q[0])
        last = n * np.log(right) + np.log(q[1:])
        choice = np.vstack([ordinary, np.maximum(first, last)])
    best = np.argmin(choice, axis=0)
    return np.min(choice, axis=0) + 0.5 * (t * tau) ** 2 + CUSHION, best


def trial(rows, n, alpha=0.01, steps=4096, ratio=RATIO):
    require(
        len(rows) == 2
        and [r["arm"] for r in rows] == [0, 1]
        and rows[0]["score_id"] == rows[1]["score_id"]
        and rows[0]["tilts"] == rows[1]["tilts"]
        and rows[0]["width"] == rows[1]["width"]
        and 2 * CUSHION < alpha < 1
        and type(n) is int
        and n > 0,
        "single test",
    )
    a, ba = envelope(rows[0], n, steps, ratio)
    b, bb = envelope(rows[1], n, steps, ratio)
    t = np.asarray(rows[0]["tilts"])
    cut = (a - log(alpha - 2 * CUSHION)) / t
    i = int(np.argmin(cut))
    z = ceil(float(cut[i]) * 1e6 + 1.0e-6) / 1e6
    j = int(np.argmin(b + t * z))
    v = float(a[i] - t[i] * z)
    w = float(b[j] + t[j] * z)
    require(v <= log(alpha - CUSHION), "size price")
    return dict(
        n=n,
        size=alpha,
        tau=rows[0]["width"] * ratio,
        threshold=z,
        false_alarm=exp(v) + CUSHION,
        power=max(0.0, float(-np.expm1(min(0.0, w))) - CUSHION),
        indices=[i, j],
        method=[int(ba[i]), int(bb[j])],
        logs=[v, w],
    )


def sufficient(rows, alpha):
    lo = 0
    n = 800

    def ok(m):
        return trial(rows, m, alpha, steps=512)["power"] >= 0.8

    while n <= 409600 and not ok(n):
        lo, n = n, n * 2
    if n > 409600:
        return {"status": "no sufficient bound on doubling grid through 409600"}
    while n - lo > 1:
        mid = (lo + n) // 2
        if ok(mid):
            n = mid
        else:
            lo = mid
    a = trial(rows, n, alpha)
    require(a["power"] >= 0.8, "upper sums")
    return a
