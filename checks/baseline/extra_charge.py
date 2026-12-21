"""Prospective secondary confidence bound for the exponential moment from the same table."""

from math import log
import numpy as np
from .common import require
from .risk import maximize, CUSHION


def tighten(table, n, S, record, delta):
    """Upper envelope using Bernstein at the (unknown) exact maximizer of the MGF."""
    require(record["arm"] in [0, 1] and record["cap"] > 0, "hidden comparison needed")
    t = np.array(record["tilts"])
    scores = np.asarray(S)[:, None] * (1 - 2 * record["arm"])
    p = record["cap"]
    require(
        record["local"] == 1.0 and 0 < delta < 1 and len(S) == table.shape[2], "shape"
    )
    v = np.expm1(scores * t)
    second = v * v
    eps = record["epsilon"]
    mass = table.sum(axis=-1) / n
    cost = (table @ second) / n
    high = second.max(axis=0)
    # Unconditional moment on the proposal, including its zero outside.
    # At the true policy achieving max M the expected squared centered error
    # is bounded by the second moment about 1.
    _, mu, _, raw, _ = maximize(cost, mass, high, np.zeros(len(t)), eps, p)
    width = np.ptp(v, axis=0)
    square = raw + (high + mu) * eps + CUSHION + 3.0e-8 * width**2
    require(np.min(square) >= 0, "square")
    h = -log(delta) / n
    noise = np.sqrt(2 * h * square) + 2 * width * h / 3 + width * 3.0e-8
    charge = width * eps
    diff = np.maximum(0.0, charge - noise)
    # Re-decide the denominator at the changed sign of the adjusted numerator.
    total = np.array(record["raw"])[::5] + np.array(record["charge"])[::5] - diff
    lo, hi = record["mass"]
    norm = np.where(total < 0, hi, lo)
    refined = np.array(record["center"])[::5] + total / norm + CUSHION
    old = np.array(record["M"])
    M = np.minimum(old, refined)
    require(
        np.all(M > 0) and np.all(M >= -np.asarray(record["upper"])[1::5] - 1e-11),
        "M bounds",
    )
    # Preserve the earlier (weaker) variance lower bound.
    return record | dict(
        M=M.tolist(),
        tightening=dict(
            previous=old.tolist(),
            square=square.tolist(),
            raw=raw.tolist(),
            mu=mu.tolist(),
            bernstein=noise.tolist(),
            discount=diff.tolist(),
            divide=norm.tolist(),
            delta=delta,
        ),
    )
