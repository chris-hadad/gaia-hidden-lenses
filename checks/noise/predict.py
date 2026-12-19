"""First forecast and locked perturbations. No observed outcome is read or estimated."""

import numpy as np
from algebra import covariance
from blocks import ANCHORS, folds, sample, forecast, predict, error, indices
from common import require
from model import infinity, sym


def fixed(c, keys, r):
    fold = folds(keys)
    m = sample(c, keys, fold, ANCHORS[-1])
    rows, _, info = forecast(m, r, ())
    if r not in rows:
        return None, info
    return rows[r], info


def stress(p, c, keys, r):
    """Reconstruction sensitivities after comparison. Never choose a new rank."""
    base, _ = fixed(c, keys, r)
    if base is None:
        return dict(unresolved=True)
    fold = folds(keys)
    h, k = indices(fold, (0,)), indices(fold, (1,))
    a, b = (indices(fold, arm) for arm in ANCHORS[-1])
    truth = c[np.ix_(h, k)]

    def report(data):
        est, inf = fixed(data, keys, r)
        t = data[np.ix_(h, k)]
        return dict(
            change=infinity(data - c),
            held_change=error(t, truth),
            relative_rank_edge=inf["at_rank"][str(r)][:2],
            forecast=None if est is None else error(est, t),
            drift=None if est is None else error(est, base),
        )

    # Separate perturbations of precision and covariance. No assumption that
    # a particular upstream rounding took place.
    alt = np.linalg.inv(p)
    require(
        infinity(alt @ p - np.eye(len(p))) < 1e-9 and infinity(alt - c) < 1e-8,
        "independent inverse",
    )
    out = {"pivoted": report(sym(alt))}
    pp = p.astype(np.float32).astype(np.float64)
    out["binary32_precision"] = dict(delta_p=infinity(p - pp), **report(covariance(pp)))
    out["binary32_covariance"] = report(c.astype(np.float32).astype(np.float64))
    from blocks import inverse_frame

    u, s, vt = inverse_frame(c[np.ix_(a, b)])
    # These are symmetric off-diagonal perturbations along the weakest retained
    # direction. The top eigenvalue of a perturbation equals its singular amplitude.
    for factor in (0.01, 0.5, 0.99):
        amount = min(0.0004, s[r - 1] * factor)
        changed = c.copy()
        w = amount * np.outer(u[:, r - 1], vt[r - 1])
        changed[np.ix_(a, b)] -= w
        changed[np.ix_(b, a)] -= w.T
        out[str(factor)] = dict(
            operator=float(amount), fraction=float(amount / s[r - 1]), **report(changed)
        )
    return out


def run(data):
    keys, _, _, _, p = data
    c = covariance(p)
    return predict(c, keys)
