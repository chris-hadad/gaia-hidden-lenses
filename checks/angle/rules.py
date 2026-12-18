"""Join the two support lists on one law. No testing on any observed outcome."""

import numpy as np
from scipy.special import ndtr
from common import require
from corner import cuts
from scale import BHALF
from rising import starting_guard
from early import UNIT, L, STAR
from horizons import piece
from profiles import turn


def build(sky, c, case, u, d):
    # Coordinates: rising geometric score, b, m, falling auxiliary score, falling candle.
    metric = case["metric"]
    B = np.linalg.inv(sky.prec[metric])
    a = np.zeros((5, 13))
    a[0] = u["w"]
    a[3] = d["w"]
    s = np.zeros((5, len(c)))
    s[0] = u["s"]
    s[4] = d["s"]
    h = np.zeros((5, 3))
    h[0, 2] = -u["a"]
    h[1, 1] = 1.0
    h[2, 0] = 1 / 0.49
    h[3, :2] = d["wd"] / [0.49, 1.0]
    C = a @ B @ a.T + s @ c @ s.T + h @ sky.full @ h.T
    vec = np.eye(5)
    up = vec[0] + u["wb"] * vec[1] + np.outer(u["wm"], vec[2])
    down = vec[4] + np.outer(d["r"], vec[3])

    def sep(mat, rhs):
        return float(min(-rhs / np.sqrt(np.sum((mat @ C) * mat, axis=1))))

    early, late, guard, gw = starting_guard(sky, c, metric, case["law"])
    scores = [
        early,
        late,
        d["low"] / np.sqrt(C[3, 3]),
        d["upper"] / np.sqrt(C[4, 4]),
        *[BHALF / np.sqrt(C[1, 1])] * 2,
    ]
    misses = [float(ndtr(1.644854 - z + 0.0001)) for z in scores]
    info = dict(up=sep(up, u["rhs"]), down=sep(down, d["high"]), guard_gaps=scores)
    drift = 0.0
    if case["tv"] is not None:
        require(
            case["scope"] == "global" and abs(case["tv"] - turn(L)) < 1e-14,
            "end target",
        )
        center = sky.target(case["law"], case["tv"], case["tv"])
        low = 100 * center.rs / (UNIT * (sky.prefix + piece(L, STAR, 0.30, 0.0)))
        drift = u["a"] * (center.t - low)
        require(drift > 0, "continuation")
    return (C, (up, u["rhs"]), (down, d["high"]), misses, drift, info), (
        a,
        s,
        h,
        guard,
        gw,
    )


def try_rule(args, tilt):
    p = cuts(args, tilt)
    if args[4]:
        q = cuts(args, tilt, offset=args[4])
        p.update(
            opposite=q["base"],
            opposite_lost=q["lost"],
            centered_lower=p["lower"],
            shift=args[4],
            lower=min(q["lower"], p["lower"]),
        )
    return dict(**p, **args[-1], cost=sum(args[3]))


def standardize(C):
    return C / np.sqrt(np.outer(C.diagonal(), C.diagonal()))
