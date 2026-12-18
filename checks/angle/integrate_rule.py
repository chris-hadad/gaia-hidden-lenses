"""Deterministic diagnostic of actual target acceptance before guard loss and thinning."""

from itertools import product
import numpy as np
from scipy.special import ndtr
from common import require


def direct(x, y, r, t, h):
    # Integrate in the first face coordinate, splitting where the diagonal goes slack.
    # Other face has mean y conditional on the first face *noise* being zero.
    s = np.sqrt(1 - r * r)

    def piece(lft, rgt, slope):
        a, w = np.polynomial.legendre.leggauss(72)
        u = lft[:, None] + (rgt - lft)[:, None] * (1 + a) / 2
        v = (y[:, None] + r * u + slope * (x[:, None] + u - h[:, None])) / s
        return (
            (rgt - lft)
            / 2
            * ((ndtr(v) * np.exp(-0.5 * u * u) / np.sqrt(2 * np.pi)) @ w)
        )

    left = np.clip(-x, -11, 11)
    mid = np.clip(h - x, -11, 11)
    return piece(left, mid, 1 / t) + piece(mid, 11 + 0 * x, 0.0)


def all_faces(C, base, facets, t, h, order, offset=0.0):
    # The random differences of thresholds live in two or three coordinates.
    p, q, c, d = base
    idx = [1, 2, 3] if len(facets[1][0]) == 3900 else [2, 3]
    W = np.vstack((p, q))
    Z = C[np.ix_(idx, idx)]
    L = np.linalg.cholesky(Z)
    xy = W @ C[:, idx] @ np.linalg.inv(Z)
    cond = W @ C @ W.T - xy @ Z @ xy.T
    a, b = np.sqrt(cond.diagonal())
    r = cond[0, 1] / (a * b)
    require(abs(r) < 0.8 and min(a, b) > 0.3, "conditional diagnostic")
    nodes, w = np.polynomial.hermite_e.hermegauss(order)
    w = w / np.sqrt(2 * np.pi)
    y = np.array(list(product(np.arange(order), repeat=len(idx))))
    weights = np.prod(w[y], axis=1)
    normal = nodes[y] @ L.T
    mass = 0.0
    for i in range(0, len(y), 512):
        sub = normal[i : i + 512]
        means = sub @ xy.T + offset * W[:, 0] - [c, d]
        movements = []
        for u, v, facet in ((p, c, facets[0]), (q, d, facets[1])):
            rows, cuts = facet[:2]
            # Evaluate all the inequalities directly. No hull search.
            use = u - rows
            require(np.max(abs(np.delete(use, idx, axis=1))) < 1e-9, "movement")
            diff = use[:, idx] @ sub.T + (cuts - v)[:, None]
            movements.append(np.maximum(0.0, np.max(diff, axis=0)))
        e, f = movements
        values = direct(
            (means[:, 0] - e) / a,
            (means[:, 1] - f) / b,
            r,
            t * b / a,
            np.maximum(h - np.minimum(e, t * f), 0.0) / a,
        )
        mass += weights[i : i + len(sub)] @ values
    return float(mass)


def diagnostic(args, rule, base, facets, orders=(9, 15, 21)):
    t, h = rule["tilt"][2:]
    tested = []
    for offset in [0.0, args[4]] if args[4] else [0.0]:
        vals = [all_faces(args[0], base, facets, t, h, n, offset) for n in orders]
        # A convergence alarm only. No use as certified quadrature.
        ref = rule["opposite"] if offset else rule["base"]
        require(
            abs(vals[-2] - vals[-1]) < 0.00005
            and rule["lower"] < vals[-1] + 0.00001
            and vals[-1] < ref + 0.00001,
            "whole decision diagnostic",
        )
        tested.append(vals)
    return dict(orders=list(orders), estimates=tested)
