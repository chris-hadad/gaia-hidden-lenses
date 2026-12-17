"""Check a small family of tests. Every reported rule is re-evaluated from fixed proposals."""

import numpy as np
from comparison import dataset
from geometry import samples
from directions import rising_score
from protect import panel, falling_score, assemble, power
from bridge import pair_score
from corner import cuts
from common import require

EDGES = [
    0.52,
    0.6,
    0.65,
    0.68,
    0.7,
    0.71,
    0.72,
    0.73,
    0.74,
    0.75,
    0.76,
    0.77,
    0.78,
    0.79,
    0.80,
    0.81,
    0.82,
    0.84,
    0.88,
]
FULL = [0.149, 0.071, 1.05, 0.47]
LINK = [0.14, 0.08, 1.0, 0.47]


def select(raw, name):
    ids = raw[0]
    masks = samples(ids, raw[2])
    k = masks["all"]
    if name == "unrepeated":
        labels, n = np.unique(ids, return_counts=True)
        k = np.isin(ids, labels[n == 1])
    elif name in masks:
        k = masks[name]
    else:
        require(name == "diagonal", "unrecognized sample")
    p, c, z, g, o = dataset(raw, k)
    if name == "diagonal":
        p = np.diag(1 / c.diagonal())
        c = np.diag(c.diagonal())
    return (p, c, z, g, o), k


def reconstruct(data, rise, ref, plan):
    f = pair_score if plan["pair"] else falling_score
    s, k, info = f(data, plan)
    args = assemble(data, rise, s, k, ref, plan)
    tilt = plan["tilt"]
    plain = power(args, tilt if len(tilt) == 2 else (0.115, 0.054))
    result = cuts(args, tilt) if len(tilt) == 4 else plain
    info.update(exposure=k)
    require(not k or plan["eps"] or plan["price"], "uncanceled shift")
    record = dict(
        rule=result,
        straight=plain["lower"],
        covariance=args[0].tolist(),
        fall=args[-1],
        weights=info,
        excess=args[4],
    )
    return record, args, s


def replay(raw, plans, check=None):
    out = {}
    for name, plan in plans.items():
        data, k = select(raw, name)
        ref = panel(data[2])
        up = plan["up"]
        require(
            up["first"] in (0.10, 0.15)
            and 0.0 < up["low"] < 0.52
            and up["bins"] == EDGES,
            "level cover",
        )
        rise = rising_score(data, up, up["low"], up["budget"])
        rows = {}
        used = []
        for label, spec in plan["rows"].items():
            require(spec["condition"] == "width" and spec["mode"] == "survey", "policy")
            row, args, s = reconstruct(data, rise, ref, spec)
            if label in ("pair-0.072", "other-0.072"):
                from algebra import basis

                used.append(
                    abs(
                        basis(data[3]).astype(np.int64).T
                        @ np.rint(1e9 * s).astype(np.int64)
                    )
                    > 0
                )
            if check is not None:
                check(name, label, raw, data, k, up, rise, ref, spec, row, args, s)
            rows[label] = row
        if name == "all":
            require(len(used) == 2 and not np.array_equal(*used), "duplicate contrast")
        out[name] = dict(early=rise[-1], rows=rows)
    return out
