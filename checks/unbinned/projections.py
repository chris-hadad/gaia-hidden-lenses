"""Cross-check upper bounds with a positive quadratic B-spline basis and checked residuals."""

import json
import numpy as np
from scipy.linalg import solve_triangular
from experiment3 import grid
from decimal import Decimal as D
from common import HERE, regular, require
from independent import original, acoustic, alternative, mirrored
from audit3 import all_masks
from trial import grid as changes
from dual3 import dual, dual_geometry


def basis(positions, transform=None):
    t = grid()
    raw = [0] * 3 + [(a + b) / 2 for a, b in zip(t[:-2], t[1:-1])] + [t[-1]] * 3
    rows = []
    if transform is not None:
        transform = [[D.from_float(float(v)) for v in row] for row in transform]
    for x in positions:
        y = min(x, t[-1])
        b = [int(a <= y < d) for a, d in zip(raw, raw[1:])]
        if y == t[-1]:
            b[-3] = 1
        for r in (1, 2):
            b = [
                (
                    (y - raw[i]) * b[i] / (raw[i + r] - raw[i])
                    if raw[i + r] != raw[i]
                    else 0
                )
                + (
                    (raw[i + r + 1] - y) * b[i + 1] / (raw[i + r + 1] - raw[i + 1])
                    if raw[i + r + 1] != raw[i + 1]
                    else 0
                )
                for i in range(len(b) - 1)
            ]
        require(min(b) >= 0 and abs(sum(b) - 1) < D("1e-50"), "partition")
        if transform is not None:
            nonzero = [(j, u) for j, u in enumerate(b) if u]
            b = [sum(row[j] * v for j, v in nonzero) for row in transform]
        rows.append(b)
    x = np.array(rows, float)
    require(np.isfinite(x).all(), "evaluation")
    return x


def bound(d, mask, z, p, form):
    if form == "full":
        # Free completion on unobserved coordinates produces a conservative Gram bound.
        y = np.zeros((len(mask), 2))
        y[mask] = d
        if not mask.all():
            y[~mask] = np.linalg.solve(
                p[np.ix_(~mask, ~mask)], -p[np.ix_(~mask, mask)] @ d
            )
        require(abs(y).max() < 0.2, "completion")
        return y.T @ p @ y, dict(reserve=0.00002)
    require(mask.all() and form == "spline", "full spline design")
    x = basis(z)
    g = x.T @ p @ x
    u = np.linalg.cholesky((g + g.T) / 2)
    r = solve_triangular(u, np.eye(len(u)), lower=True)
    f = basis(z, r)
    empirical = f.T @ p @ f
    # The mathematical basis uses the displayed floating coefficients r as exact.
    require(
        np.max(abs(r)) < 20
        and np.max(abs(f)) < 1.0
        and np.linalg.norm(r @ u - np.eye(len(u)), ord=np.inf) < 1e-8,
        "basis condition",
    )
    err = float(np.linalg.norm(empirical - np.eye(len(u)), ord=np.inf))
    A = abs(f)
    V = 1.0e-12 * (np.abs(p) @ A)
    error = 2 * (A.T @ V) + 3e-9
    delta = err + float(np.linalg.norm(error, ord=np.inf))
    require(delta < 1.0e-4, "orthogonality")
    b = f.T @ p @ d
    require(np.linalg.norm(b) < 8 and abs(d).max() < 0.2, "profile sizes")
    berr = np.linalg.norm(2 * A.T @ (1e-12 * (np.abs(p) @ abs(d))) + 2e-9)
    reserve = float(2 * berr * (8 + berr) / (1 - delta) + 0.00002)
    require(reserve < 0.0001, "projection budget")
    return b.T @ b / (1 - delta), dict(
        reserve=reserve, gram_error=delta, coord_error=float(berr)
    )


def replay(refined=False):
    ids, z, p, c = original()
    h = json.loads(regular(HERE / "histories.json"))
    duals = json.loads(regular(HERE / "dual.json"))
    extra = json.loads(regular(HERE / "price.json"))
    if refined:
        extra = json.loads(
            regular(
                HERE / ("polished.json" if refined == "polished" else "refined.json")
            )
        )
    cases = {}
    for key in ("middle", "all"):
        mask = all_masks(ids, z)[key]
        zz = np.array(z)[mask]
        vector = alternative(np.array(zz, float), changes())
        names = (
            ["middle-baseline", "middle-paper", "middle-shared", "middle-shared-paper"]
            if key == "middle"
            else ["all-free"]
        )
        if refined:
            names = []
        for name in names + ([] if key == "middle" else list(extra)):
            for form in ["full", "spline"] if name == "all-free" else ["full"]:
                if name in extra:
                    r = extra[name]
                    pair = r["original"]
                    law = h["all-free"]["case"]
                    tau = float(name)
                else:
                    r = duals[name + "-" + form]
                    pair = {s: h[name][s][r["choices"][s]] for s in ("up", "down")}
                    law = h[name]["case"]
                    tau = 0.00225
                X = []
                V = []
                for side in ("up", "down"):
                    rec = pair[side]
                    require(rec["sign"] == side and rec["m"] >= 0.288, "narrow band")
                    a, b, e = vector(rec, law)
                    if tau != 0.00225:
                        e = e * 0.00225 / tau
                    C, order = acoustic(law["metric"])
                    X.append(np.r_[np.linalg.solve(np.linalg.cholesky(C), a[order]), e])
                    step = rec["delta"]
                    require(abs(step) <= law["step"], "common target")
                    V.append(b + rec["offset"] + step * (np.array(zz, float) <= 0.10))
                G, meta = bound(np.transpose(V), mask, zz, p, form)
                G = G + np.array(X) @ np.transpose(X)
                require(abs(G - r["gram"]).max() < 0.001, "Gram cross-check")
                J = (G + G.T) / 2 + meta["reserve"] * np.eye(2)
                uvh = dual_geometry(J)
                val = dual(J, r["multipliers"])
                second = mirrored(J, r["multipliers"])
                require(
                    abs(val - second) < 1e-8
                    and min(uvh) > 1
                    and max(r["multipliers"]) < 4,
                    "integral",
                )
                cases[name + "-" + form] = dict(
                    **meta,
                    upper=float(val + 0.00001),
                    difference=float(abs(val - second)),
                    geometry=list(uvh),
                )

    return cases
