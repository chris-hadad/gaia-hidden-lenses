"""Finite-sample bounds for a bounded score on a selected iid experiment."""

import math
import numpy as np
from .common import pack, require, sha

CUSHION = 2.0e-8


def maximize(cost, mass, width, center, eps, p=0.20, local=1.0):
    """Simultaneous conditional-mean bounds, columns = fixed functions.

    Any nonnegative multiplier suffices. Choose it by a weighted quantile
    of the first hidden option beating ordinary, then verify the exact dual.
    This is safe even when the proposal frequencies differ by type.
    """
    m = mass[:, :, None]
    require(
        0 <= p <= local <= 1 and mass.ndim == 2 and m.shape[:2] == cost.shape[:2],
        "dimensions",
    )
    if p == 0 or mass.shape[1] == 1:
        # Ordinary parent alone, including the eligibility normalization.
        total = mass[:, 0].sum()
        require(0 < total <= 1 + 1e-10, "ordinary denominator")
        raw = cost[:, 0].sum(axis=0) - total * center
        bound = center + (raw + eps * width) / total + CUSHION
        return bound, np.zeros_like(width), eps * width, raw, np.full_like(width, total)
    minimum = mass.min(axis=1).sum()
    maximum = mass.max(axis=1).sum()
    require(0 < minimum <= maximum, "no common empirical denominator")
    z = cost - m * center
    base = z[:, :1]
    loss = (1 - p) * m[:, 1:] + p * m[:, :1]
    gain = z[:, 1:] - base
    ratios = np.divide(gain, loss, out=np.zeros_like(gain), where=loss > 0)
    transition = ratios.max(axis=1)
    order = np.argsort(-transition, axis=0, kind="stable")
    target = p * mass[:, 0].sum() + eps
    cum = np.cumsum(local * mass[:, 0][order], axis=0)
    idx = (cum < target).sum(axis=0)
    where = np.minimum(idx, len(mass) - 1)
    positions = np.take_along_axis(order, where[None, :], axis=0)[0]
    lam = np.where(
        idx < len(mass),
        np.maximum(0.0, transition[positions, np.arange(len(idx))]),
        0.0,
    )
    require(np.isfinite(lam).all() and lam.min() >= 0, "dual")
    # Exact empirical upper envelope, including ordinary at each node.
    penalty = m * ((np.arange(m.shape[1]) > 0)[None, :, None] - p)
    adjusted = z - lam * penalty
    ordinary = adjusted[:, 0, :]
    worst = (ordinary + local * (adjusted.max(axis=1) - ordinary)).sum(axis=0)
    require(np.all(worst + 1e-11 >= ordinary.sum(axis=0)), "ordinary policy")
    charge = (width + lam) * eps
    total = worst + charge
    denom = np.where(total < 0, maximum, minimum)
    upper = center + total / denom + CUSHION
    return upper, lam, charge, worst, denom


def features(scores, tilts):
    # M, -M, M', -M', -M''.
    x = scores[:, None]
    y = np.exp(x * tilts)
    return np.stack([y, -y, y * x, -y * x, -y * x * x], axis=2).reshape(len(scores), -1)


def certify(table, scores, n, tilts, delta, local=1.0, p=0.20, *, arm, rule):
    """table is selected occurrence weight by node, type and reported cell."""
    require(
        table.ndim == 3 and np.min(table) >= 0 and table.shape[-1] == len(scores),
        "table",
    )
    require(
        n > 0 and 0 < delta < 1 and np.all(tilts > 0) and np.isfinite(scores).all(),
        "parameters",
    )
    require(
        arm in (0, 1) and type(arm) is int and isinstance(rule, str) and bool(rule),
        "score assignment",
    )
    if p == 0:
        table = table[:, :1]
    score_id = sha(pack(dict(rule=rule, scores=scores.tolist(), cap=p, local=local)))
    scores = scores * (1 - 2 * arm)
    # Per-proposal TV for the wide-arc expansion and phase interpolation.
    eps = math.sqrt(-math.log(delta) / (2 * n)) + 3e-8
    mass = table.sum(axis=2) / n
    require(mass.max(axis=1).sum() <= 1 + 1.0e-10, "more rows than proposals")
    require(mass.min(axis=1).sum() > 0, "empty empirical comparison")
    f = features(scores, tilts)
    low, high = f.min(axis=0), f.max(axis=0)
    cost = (table.reshape(-1, len(scores)) @ f / n).reshape(*mass.shape, -1)
    center = cost[:, 0, :].sum(axis=0) / mass[:, 0].sum()
    upper, lam, charge, raw, norm = maximize(
        cost, mass, high - low, center, eps, p, local
    )
    upper = np.minimum(upper, high + CUSHION)
    require((upper >= low - 1.0e-10).all(), "expectation range")
    M, negM, mean, negmean, negsecond = upper.reshape(-1, 5).T
    Mlow = -negM
    require(np.all((Mlow > 0) & (M >= Mlow) & (mean >= -negmean)), "tilt envelope")
    v = np.maximum(
        0, -negsecond / M - (np.maximum(mean, negmean) / Mlow) ** 2 - CUSHION
    )
    R = float(np.ptp(scores))
    require(R > 0 and np.all(v <= R * R / 4 + 1.0e-10), "tilted variance")
    return dict(
        arm=arm,
        score_id=score_id,
        epsilon=eps,
        tilts=tilts.tolist(),
        M=M.tolist(),
        v=v.tolist(),
        width=R,
        local=local,
        cap=p,
        upper=upper.tolist(),
        mass=[float(mass.min(axis=1).sum()), float(mass.max(axis=1).sum())],
        center=center.tolist(),
        dual=lam.tolist(),
        raw=raw.tolist(),
        charge=charge.tolist(),
        divide=norm.tolist(),
    )


def log_constants(row, n, tau, steps=4096):
    """Upper sum for the tilted inversion bound, logarithms before threshold."""
    t = np.asarray(row["tilts"])
    v = np.asarray(row["v"])
    M = np.asarray(row["M"])
    R = row["width"]
    require(
        min(t) > 0
        and min(v) >= 0
        and min(M) > 0
        and R > 0
        and tau > 0
        and n >= 1
        and steps > 0,
        "inverse",
    )
    end = math.pi / R
    f = np.arange(steps) * (end / steps)
    loss = np.square(np.sin(f * R / 2)) * (2 * n / R**2)
    denom = np.sqrt(t[:, None] ** 2 + f[None, :] ** 2)
    integrals = np.sum(
        np.exp(-v[:, None] * loss - 0.5 * (tau * f) ** 2) / denom, axis=1
    ) / (R * steps)
    tail = math.exp(-0.5 * (tau * end) ** 2) / (math.pi * (tau * end) ** 2)
    pref = np.minimum(1.0, integrals + tail + CUSHION)
    return n * np.log(M) + 0.5 * (t * tau) ** 2 + np.log(pref) + CUSHION, pref


def decision(rows, n, size=0.01, ratio=0.90, steps=4096):
    require(0 < 2 * CUSHION < size < 1, "size")
    require(
        rows[0]["width"] == rows[1]["width"] and rows[0]["tilts"] == rows[1]["tilts"],
        "same score",
    )
    require(
        len(rows) == 2
        and [row.get("arm") for row in rows] == [0, 1]
        and bool(rows[0].get("score_id"))
        and rows[0]["score_id"] == rows[1].get("score_id"),
        "opposite directions of one score",
    )
    tau = rows[0]["width"] * ratio
    t = np.asarray(rows[0]["tilts"])
    a, pref0 = log_constants(rows[0], n, tau, steps)
    b, pref1 = log_constants(rows[1], n, tau, steps)
    choices = (a - math.log(size - 2 * CUSHION)) / t
    i = int(np.argmin(choices))
    cut = math.ceil(float(choices[i]) * 1.0e6 + 1.0e-6) * 1.0e-6
    miss = b + cut * t
    j = int(np.argmin(miss))
    return dict(
        n=n,
        size=size,
        tau=tau,
        threshold=cut,
        false_alarm=float(math.exp(a[i] - cut * t[i]) + CUSHION),
        power=max(0.0, float(-math.expm1(min(0.0, miss[j])) - CUSHION)),
        directions=[
            dict(index=k, tilt=float(t[k]), prefactor=float(pre[k]))
            for k, pre in [(i, pref0), (j, pref1)]
        ],
    )


def price(rows, size=0.01, target=0.8):
    """Some sufficient price. No assumption on monotonicity is needed for validity."""

    def succeeds(n):
        return decision(rows, n, size, steps=1024)["power"] >= target

    lo, hi = 0, 800
    while hi <= 409600 and not succeeds(hi):
        lo, hi = hi, 2 * hi
    if hi > 409600:
        return dict(held=True, reason="no certificate on doubling grid through 409600")
    while hi - lo > 1:
        m = (lo + hi) // 2
        if succeeds(m):
            hi = m
        else:
            lo = m
    r = decision(rows, hi, size)
    require(r["power"] >= target and r["false_alarm"] < size, "tail price")
    return r
