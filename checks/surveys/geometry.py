"""Anonymous overlap, rank, frame and repeat checks. No group roster or row results."""

from collections import Counter
from decimal import Decimal
from itertools import combinations
import json
import numpy as np
from scipy.linalg import pinvh
from common import HERE, regular, require
from loading import load
from readers import masks, first_eligible, rounded_masks
from algebra import (
    basis,
    components,
    edges,
    marginal,
    covariance,
    metric_bounds,
    two_ways,
    repeat_blocks,
    repeat_equivalence,
    certify_means,
    Residual,
    check_rank,
)
from profiles import Curve
from trial import grid
from reference import a


def samples(ids, z):
    out = masks(z)
    for key in ("all", "near", "middle", "low"):
        out["first" if key == "all" else key + "-first"] = first_eligible(ids, out[key])
    return out


def rank_graph(x, keys):
    f, j, k = edges(keys)
    labels = components(x, j, k)
    return len(set(labels))


def span(v):
    return [float(min(v)), float(max(v))] if len(v) else None


def graph(x, ids, groups, c, info):
    rows = {}
    for i, o in enumerate(ids):
        rows.setdefault(o, []).append(i)
    pairs = [ab for g in rows.values() for ab in combinations(g, 2)]
    f, j, k = edges(ids)
    comp = components(x, j, k)
    n = x.shape[1]
    rank = n - len(set(comp))
    result = dict(
        keys=len(rows),
        repeated=sum(len(v) > 1 for v in rows.values()),
        pairs=len(pairs),
        edges=len(j),
        same_group_pairs=sum(bool(groups[i] == groups[t]) for i, t in pairs),
        cross_keys=sum(len({groups[i] for i in v}) > 1 for v in rows.values()),
        connected_sizes=sorted(Counter(comp).values(), reverse=True),
        rank=rank,
        isolated=sum(v == 1 for v in Counter(comp).values()),
    )
    if not pairs:
        return result
    i, t = np.array(pairs).T
    us = c[np.ix_(i, i)] - c[np.ix_(i, t)] - c[np.ix_(t, i)] + c[np.ix_(t, t)]
    e = x[i] - x[t]
    F = pinvh((us + us.T) / 2, rtol=1e-10, return_rank=True)
    full = e.T @ F[0] @ e
    require(F[1] == len(j), "pair rank")
    err = np.max(abs(full - info))
    require(err < 1e-7, "edge information")
    wrong = e.T @ np.diag(1 / us.diagonal()) @ e
    inv = pinvh(info, rtol=1e-10, return_rank=True)
    require(inv[1] == rank, "pseudoinverse")
    A = np.eye(n)
    links = np.array(
        [A[r] - A[s] for r, s in combinations(range(n), 2) if comp[r] == comp[s]]
    ).reshape(-1, n)
    dist = np.sqrt(np.sum((links @ inv[0]) * links, axis=1))
    if rank:
        require(np.max(abs(links @ inv[0] @ info - links)) < 1e-7, "estimable")
    r = c[i, t] / np.sqrt(c[i, i] * c[t, t])
    b, d = (i + 1) % len(ids), (t + 1) % len(ids)
    shifted = c[b, d] / np.sqrt(c[b, b] * c[d, d])
    result.update(
        pair_rank=int(F[1]),
        nullity=len(pairs) - len(j),
        precision_error=float(err),
        incorrect_trace_ratio=float(np.trace(wrong) / np.trace(info)) if rank else None,
        median_r=float(np.median(r)),
        above_20=int(sum(r > 0.20)),
        shifted_median=float(np.median(shifted)),
        shifted_above=int(sum(shifted > 0.20)),
        finite=len(links),
        unidentified=n * (n - 1) // 2 - len(links),
        sd_range=span(dist),
        sd_median=float(np.median(dist)) if rank else None,
        below_010=int(np.sum(dist <= 0.010)),
        below_004=int(np.sum(dist <= 0.004)),
    )
    return result


def previous(z, p, x):
    # Reconstruct only the preceding three hypothetical comparisons.
    doc = json.loads(regular(HERE.parent / "unbinned" / "step-score.json"))
    t = Curve(z)
    z = t.z
    a = (z > 0.1) & (z <= 0.15)
    b = (z > 0.44) & (z <= 0.58)
    delta = a / a.sum() - b / b.sum()
    upper = z > doc["first"]
    lower = z <= doc["last"]
    _, d, _ = Curve(z[upper], grid()).evaluate(np.array(doc["q"]), doc["m_rise"])
    _, h, _ = t.evaluate(np.full(t.n, doc["u"]), 0.28)
    up = np.zeros(len(p))
    down = np.zeros(len(p))
    up[upper] = -Residual(marginal(p, upper), np.ones((sum(upper), 1))).apply(d)[0]
    down[lower] = -Residual(marginal(p, lower), basis(z[lower] <= 0.10)).apply(
        h[lower]
    )[0]
    up = np.rint(up * 1e9).astype(np.int64)
    up[np.argmax(abs(up))] -= up.sum()
    down = step_sign(z, down)
    require(up.sum() == down.sum() == down[z <= 0.1].sum() == 0, "old cancellation")
    w = np.array([delta, up / 1e9, down / 1e9])
    require(
        np.max(abs(w @ np.column_stack((np.ones(len(z)), z <= 0.1)))) < 1e-8, "old step"
    )
    check_rank(w.T, 3)
    v = w @ x
    return dict(
        rank=int(np.linalg.matrix_rank(v)),
        sum_abs=np.sum(abs(v), axis=1).tolist(),
        all_cancel=bool(np.max(abs(v)) < 1e-8),
        coeff_norm=np.linalg.norm(w, axis=1).tolist(),
    )


def step_sign(z, d):
    # Same operations in stable file order as the previous edition.
    order = np.argsort(z, kind="stable")
    start = order[z[order] <= 0.1]
    mid = order[(z[order] > 0.1) & (z[order] <= 0.2)]
    late = order[z[order] > 0.2][::-1]
    t = 0.28 * (1 + z) ** 3 + 0.00009 * (1 + z) ** 4 - 0.0013
    for j in [start, mid]:
        u = np.maximum(np.cumsum(d[j]), 0)
        if j is start:
            u[-1] = 0.0
        d[j] = np.diff(np.r_[0, u])
    d[late] = t[late] * np.diff(np.r_[0, np.minimum(0.0, np.cumsum(d[late] / t[late]))])
    d[mid[-1]] -= d[order].sum()
    y = np.rint(d * 1e9).astype(np.int64)
    cost = 0.0
    for j in late:
        cost += y[j] / t[j]
        if cost > -100:
            move = int(np.ceil((cost + 100) * t[j]))
            cost -= move / t[j]
            y[j] -= move
    for j in [start, mid]:
        v = np.maximum(np.cumsum(y[j]), 0)
        v[-1] = 0 if j is start else -y[late].sum()
        y[j] = np.diff(np.r_[0, v])
    return y


def audit():
    ids, g, z, h, p = load()
    a.moments()
    a.normal_check()
    c = covariance(p)
    metric = metric_bounds(p, c)
    require(
        metric["inverse_residual"] < 2e-8
        and metric["norm"] < 1200
        and metric["refined_floor"] > 0.12,
        "precision bounds",
    )
    keep = samples(ids, z)
    for row in rounded_masks(z).values():
        require(
            all(np.array_equal(keep[k], m) for k, m in row.items()), "rounded change"
        )
    result = dict(
        n=len(z),
        metric=metric,
        frames=sum(x != y for x, y in zip(z, h, strict=True)),
        endpoints={k: z.count(Decimal(k)) for k in ("0", ".0233", ".10", ".85", "2.4")},
        cuts={},
    )
    for name, mask in keep.items():
        zz = np.array(z, float)[mask]
        labels = g[mask]
        keys = ids[mask]
        x = basis(labels)
        sub = c[np.ix_(mask, mask)]
        q = marginal(p, mask)
        inverse = np.linalg.norm(sub @ q - np.eye(len(q)), ord=np.inf)
        require(inverse < 1e-7, "Schur")
        step = zz <= 0.1
        both = basis(labels, step)
        # Non-cosmological controls over the whole row space including differences within ties.
        d = np.column_stack(
            [0.01 * zz, 0.02 * np.cos(17 * zz), 0.03 * np.sin(np.arange(len(q)))]
        )
        err = repeat_equivalence(q, sub, x, keys, d)
        f, j, k, v, H, u, e, r, b, cond, corrected, info = repeat_blocks(sub, x, keys)
        res = graph(x, keys, labels, sub, info)
        if name == "all":
            require(
                (
                    res["keys"],
                    res["pairs"],
                    res["repeated"],
                    res["above_20"],
                    res["shifted_above"],
                )
                == (2742, 175, 111, 124, 26),
                "alignment",
            )
            result["certified_ranks"] = certify_means(p, ids, x, H, corrected)
            result["old"] = previous(z, p, x)
            result["amplitude_control"] = float(
                np.max(abs(x.T @ Residual(q, x).apply(d)[0]))
            )
        active = x[f].sum(axis=0) > 0
        oth = np.column_stack([x[:, active], np.eye(len(q))[:, j]])
        raw = Residual(q, oth).gram(d)
        selected = np.zeros(len(zz), bool)
        selected[f] = True
        first = Residual(marginal(q, selected), x[f][:, active]).gram(d[f])
        test = np.max(abs(first - raw))
        require(test < 1e-7, "independent offsets")
        r_z = rank_graph(x, zz)
        width = x.sum(axis=0)
        ranges = [(zz[k].min(), zz[k].max()) for k in x.T.astype(bool)]
        overlap = sum(
            max(lo, a) < min(hi, b) for (lo, hi), (a, b) in combinations(ranges, 2)
        )
        if name.endswith("-first") and len(j) == 0:
            # No pair covariance or new rank information beyond the marginal check.
            check_rank(x, x.shape[1])
            check_rank(both, both.shape[1])
            checks = {}
        else:
            checks = {
                k: two_ways(q, sub, design, d)
                for k, design in (
                    ("labels", x),
                    ("plus_step", both),
                    ("step_only", basis(step)),
                )
            }
        result["cuts"][name] = dict(
            n=len(zz),
            rows_removed=len(z) - len(zz),
            z=len(set(zz)),
            groups=x.shape[1],
            rows_range=span(width),
            singletons=int(sum(width == 1)),
            crossing=int(np.sum(((x.T @ step) > 0) & ((x.T @ (~step)) > 0))),
            overlapping_intervals=int(overlap),
            z_components=r_z,
            shape_rank=len(set(zz)) - r_z,
            split_keys=len(set(keys) & set(ids[~mask])),
            split_groups=len(set(labels) & set(g[~mask])),
            step_and_group_rank=both.shape[1],
            checks=checks,
            graph=res,
            independent_offset_error=test,
            conditional_reconstruction=err,
            rank_effect=check_rank(x, x.shape[1]),
            inverse_residual=inverse,
            wrong_precision=np.linalg.norm(q - p[np.ix_(mask, mask)], ord=np.inf),
        )
    return result
