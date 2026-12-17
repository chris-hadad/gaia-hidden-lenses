"""Construct a single comparison using only two anonymous survey levels."""

from itertools import combinations
import numpy as np
from common import require
from algebra import basis, components, edges
from directions import prepare, rounded
from protect import repair, prefix


def pair_score(data, plan, method="range"):
    _, _, z, g, keys = data
    law, k = prepare(data, plan["limit"])
    t = law.curve
    x = law.x
    _, d, _ = t.evaluate(np.full(t.n, plan["level"]), 0.28)
    p = law.w
    h = x.T @ p @ x
    inv = np.linalg.inv(h)
    beta = -np.linalg.solve(h, x.T @ (p @ d))
    n = len(beta)
    vec = np.eye(n)
    full = basis(g)
    _, j, k2 = edges(keys)
    comp = components(full, j, k2)
    active = np.isin(np.unique(g), np.unique(g[k]))
    c = comp[active]
    slopes = []
    for a, b in combinations(range(n), 2):
        if c[a] == c[b]:
            continue
        v = vec[a] - vec[b]
        gain = (v @ beta) ** 2 / (plan["price"] ** 2 + v @ inv @ v)
        slopes.append((gain, a, b))
    require(method == "range" and slopes, "cross-component links")
    slopes.sort(reverse=True)
    top, a, b = slopes[plan.get("choice", 0)]
    v = vec[a] - vec[b]
    # Refit offset levels for a measured difference. The rank-one update is checked directly.
    r = plan["price"]
    adj = beta - (inv @ v) * (v @ beta) / (r * r + v @ inv @ v)
    direct = -np.linalg.solve(h + np.outer(v, v) / r**2, x.T @ (p @ d))
    require(abs(adj - direct).max() < 1e-10, "offset update")
    s = -p @ (d + x @ adj)
    trial, cnt = repair(z[k], x, p, s, mode=plan["condition"])
    merged = x.copy()
    merged[:, a] += x[:, b]
    merged = np.delete(merged, b, axis=1)
    w = np.zeros(len(z), np.int64)
    w[k] = rounded(trial, merged)
    e, f = prefix(z[k], w[k], mode=plan["condition"])
    total = full.astype(np.int64).T @ w
    require(
        e.min() >= 0
        and f.min() > 60
        and w.sum() == 0
        and np.count_nonzero(total) == 2
        and len(set(comp[total != 0])) == 2,
        "link or order",
    )
    return (
        w / 1.0e9,
        float(abs(total).sum() / 2.0e9),
        dict(
            active=cnt,
            min_early=float(e.min()),
            min_late=float(f.min()),
            norm=float(abs(w).sum() / 1.0e9),
            eligible=len(slopes),
            linked_labels=int(np.count_nonzero(total)),
            across=True,
        ),
    )
