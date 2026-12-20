"""Finite-sample bounds for a bounded score on a selected iid experiment."""

import math
import numpy as np
from .common import require, sha, pack

CUSHION = 2.0e-8


def maximize(cost, mass, width, center, eps, p=0.20, local=1.0):
    """Simultaneous conditional-mean bounds, columns = fixed functions.

    Any nonnegative multiplier suffices. Choose it by a weighted quantile
    of the first hidden option beating ordinary, then verify the exact dual.
    This is safe even when the proposal frequencies differ by type.
    """
    m = mass[:, :, None]
    require(
        0 < p <= local <= 1 and mass.ndim == 2 and m.shape[:2] == cost.shape[:2],
        "dimensions",
    )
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
    score_id = sha(pack(dict(rule=rule, scores=scores.tolist(), cap=p, local=local)))
    scores = scores * (1 - 2 * arm)
    eps = math.sqrt(-math.log(delta) / (2 * n))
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
