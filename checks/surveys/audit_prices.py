"""Independent replay of price claims, including direct augmented least squares on all links."""

from itertools import combinations
import json
import numpy as np
from scipy.linalg import solve_triangular, cholesky
from common import HERE, regular, require
from algebra import basis, components, edges
from pricing import price, signed
from independent import original, ceiling
from profiles import Curve
from reference import bao
from trial import grid
from certificates import select
from bridge import pair_score


def record(k):
    return json.loads(regular(HERE / (k + ".json")))


def direct(data, rec, root, X):
    p, c, z, g, ids = data
    t = Curve(z, grid(), order=12)
    ac = []
    sn = []
    for s in ("up", "down"):
        row = rec["pair"][s]
        sign = 1 if s == "up" else -1
        q = np.array(row["levels"])
        m = row["m"]
        require(
            min(q) > 0
            and np.all(sign * np.diff(q) >= 0)
            and row["sign"] == s
            and max(q) < 5
            and 0.288 <= m <= 0.31,
            "profile",
        )
        y, d, _ = t.evaluate(q, m)
        noise = np.array(bao.covariance("release", True), float)
        ac.append(
            np.r_[
                solve_triangular(cholesky(noise, lower=True), y, lower=True),
                (m - 0.30) / 0.00225,
            ]
        )
        sn.append(d)
    y = solve_triangular(root, np.transpose(sn), lower=True)
    intercept = np.linalg.lstsq(X, -y, rcond=1.0e-12)[0]
    res = y + X @ intercept
    Qa = np.array(ac) @ np.transpose(ac)
    G = Qa + res.T @ res
    require(np.linalg.norm(G - rec["G"]) < 1.0e-7, "independent integral")
    return Qa, y


def agree(first, second, selected):
    require(first == second == selected, "surviving pairs do not match")


def challenge(data, objects, links, local_sets):
    p, c, z, g, keys = data
    x = basis(g)
    j, a, b = edges(keys)
    graph = components(x, a, b)
    R = cholesky(c, lower=True)
    X = solve_triangular(R, x, lower=True)
    signals = [direct(data, o, R, X) for o in objects]
    n = X.shape[1]
    V = np.eye(n)
    choices = record("choices")["all"]["rows"]
    selected = set()
    denom = 0
    for key in ("pair-0.072", "other-0.072"):
        plan = choices[key]
        require(
            plan["price"] == 0.072 and plan["pair"] and not plan["eps"],
            "comparison target",
        )
        s, scale, _ = pair_score(data, plan)
        beta = x.astype(np.int64).T @ np.rint(1.0e9 * s).astype(np.int64)
        active = np.flatnonzero(beta)
        require(
            len(active) == 2
            and graph[active[0]] != graph[active[1]]
            and sorted(beta[active]) == [-round(1.0e9 * scale), round(1.0e9 * scale)],
            "two-level statistic",
        )
        selected.add(tuple(active))
    require(len(selected) == 2, "different links")
    answer = {}
    for tau in (0.072, 0.080):
        book = links[str(tau)]
        feasible = set()
        inside = 0
        rejected = []
        for m, other in combinations(range(n), 2):
            v = V[m] - V[other]
            Y = np.vstack([X, v / tau])
            high = 1.0
            for (ac, d), w in zip(signals, book["weights"], strict=True):
                # Refit the two rivals in a single augmented whitened system.
                y = np.vstack([d, np.zeros(2)])
                coef, _, rank, _ = np.linalg.lstsq(Y, -y, rcond=1.0e-12)
                require(rank == n, "link rank")
                residual = y + Y @ coef
                matrix = ac + residual.T @ residual
                val = ceiling(matrix, w)[0]
                high = min(val, high)
                denom += 1
            if high >= 0.8:
                feasible.add((m, other))
                inside += int(graph[m] == graph[other])
            else:
                rejected.append(high)
        require(
            len(feasible) == book["unknown"]
            and inside == 0
            and abs(max(rejected) - book["excluded_ceiling"]) < 1e-8,
            "census",
        )
        agree(local_sets[tau], feasible, selected if tau == 0.072 else set())
        answer[str(tau)] = dict(
            not_excluded=len(feasible),
            excluded=len(rejected),
            largest_excluded=max(rejected),
            connected_survivors=inside,
            sets_agree=True,
        )
    return dict(census=answer, augmented_solves=denom)


def run():
    ids, g, z, p, c = original()
    raw = ids, g, z, None, p, c
    data, k = select(raw, "all")
    cases = record("priced") | record("edge")
    saved = {}
    R = cholesky(c, lower=True)
    X = solve_triangular(R, basis(g), lower=True)
    for label, rec in cases.items():
        direct(data, rec, R, X)
        ref = rec["price"]
        if label.startswith("link-"):
            ans = price(
                data,
                rec,
                ref["sigma"],
                ref["angles"],
                ref["bars"],
                np.array(ref["weights"]),
            )
        else:
            ans = signed(data, rec, ref["radius"])
        require(abs(ans["upper"] - ref["upper"]) < 1e-7, "pricing")
        saved[label] = ans
    auxiliary = record("supplement")
    records = [
        record("polished")["all"],
        cases["link-0.076"],
        cases["link-0.08"],
        *auxiliary,
    ]
    import census_links

    # Compare both exact sets against the constructive choices in this process only.
    local_sets = {}
    links = census_links.run(local_sets)
    info = challenge(data, records, links, local_sets)
    local_sets.clear()
    # A second set of directions and half the angular cell width.
    r = cases["link-0.082"]
    precise = price(
        data, r, 0.082, size=4096, n=99, weights=np.array(r["price"]["weights"])
    )
    require(
        precise["upper"] < 0.8
        and saved["link-0.082"]["upper"] < 0.8
        and saved["bias-0.01105"]["upper"] < 0.8,
        "missing decision",
    )
    return links, dict(checked=saved, refinement=precise, **info)
