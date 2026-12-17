"""The same pair with and without direct calibration information."""

from itertools import combinations
import json
import numpy as np
from common import HERE, regular, require
from comparison import inputs, dataset
from algebra import (
    Residual,
    basis,
    edges,
    components,
    repeat_blocks,
    marginal,
    certify_means,
    covariance,
)
from pricing import base
from independent import alternative
from trial import grid


def census(z, ids, x, c):
    f, j, k = edges(ids)
    graph = components(x, j, k)
    _, b, d = edges(z)
    ties = components(x, b, d)
    r = x.argmax(axis=1)

    def simple(i, j):
        return {
            tuple(sorted((int(r[s]), int(r[t]))))
            for s, t in zip(i, j, strict=True)
            if r[s] != r[t]
        }

    direct = set()
    for key in np.unique(ids[j]):
        for i, other in combinations(np.flatnonzero(ids == key), 2):
            direct |= simple([i], [other])
    shared = set()
    ranges = []
    for u in x.T.astype(bool):
        ranges.append((min(z[u]), max(z[u])))
    for a, b in combinations(range(x.shape[1]), 2):
        if max(ranges[a][0], ranges[b][0]) < min(ranges[a][1], ranges[b][1]):
            shared.add((a, b))
    allpairs = list(combinations(range(x.shape[1]), 2))
    diff = c[j, j] + c[k, k] - 2 * c[j, k]
    return dict(
        direct=len(direct),
        all_pairs=len(allpairs),
        redshift_span=len(shared),
        overlapping_without_repeat=len(shared - direct),
        overlap_separate=sum(int(graph[a] != graph[b]) for a, b in shared),
        tied_components=len(set(ties)),
        difference_sd_range=[float(np.sqrt(min(diff))), float(np.sqrt(max(diff)))],
        matched_cross_pairs=int(sum(r[j] != r[k])),
        anchors=len(f),
    )


def decompose(data, row):
    p, c, z, g, ids = data
    x = basis(g)
    f, j, k, v, h, u, e, r, b, cond, t, F = repeat_blocks(c, x, ids)
    certify_means(p, ids, x, h, t)
    G, H, beta, _ = base(data, row)
    full = Residual(p, x)
    fixed = alternative(z, grid())
    d = np.array([fixed(row["pair"][s], row["case"])[1] for s in ("up", "down")]).T
    require(np.array_equal(d[j], d[k]), "equal signals")
    common = np.ones((len(d), 1))
    keep = np.isin(np.arange(len(c)), f)
    first = Residual(marginal(p, keep), basis(g[f]))
    avg = Residual(covariance(v), h)
    dropped = Residual(covariance(cond), t)
    together = Residual(dropped.p, t, F)
    Y = full.gram(d)
    const = d[f]
    Z = dropped.gram(const)
    q = together.gram(const)
    upper = Residual(p, basis(components(x, j, k)[x.argmax(axis=1)])).gram(d)
    # A hypothetical revelation of all within-component relative levels is the infinite limit.
    free = dropped.apply(const)[1]
    balanced = together.apply(const)[1]
    E = balanced.T @ F @ balanced
    D = (free - balanced).T @ together.x.T @ together.px @ (free - balanced)
    err1 = np.max(abs(D + E + Z - Y))
    err2 = np.max(abs(Y - q))
    err3 = np.max(abs(beta - balanced))
    # With a common level the independent difference block is pure noise.
    intercept = Residual(p, common).gram(d)
    avg0 = Residual(avg.p, h.sum(axis=1, keepdims=True)).gram(const)
    independent = Residual(dropped.p, t.sum(axis=1, keepdims=True)).gram(const)
    err4 = np.max(abs(intercept - independent))
    # Treating the two raw blocks as independent changes both the mean and the covariance.
    wrong = Residual(avg.p, h, F).gram(const)
    require(
        max(err1, err2, err3, err4) < 1.0e-7
        and min(np.linalg.eigvalsh(Y - Z)) > -1.0e-9
        and min(np.linalg.eigvalsh(upper - Y)) > -1.0e-9,
        "reconstruction",
    )
    return dict(
        positions=census(z, ids, x, c),
        max_error=max(err1, err2, err3, err4),
        all_sq=np.diag(G).tolist(),
        noncandle_sq=np.diag(G - Y).tolist(),
        candle_only={
            key: np.diagonal(val).tolist()
            for key, val in {
                "all": Y,
                "first": first.gram(const),
                "arithmetic": avg.gram(const),
                "decorrelated": Z,
                "direct_charge": E,
                "refit": D,
                "known_connected": upper,
                "zero_cross_wrong": wrong,
                "one_level": intercept,
                "one_level_means": avg0,
                "one_level_first": Residual(first.p, common[f]).gram(const),
            }.items()
        },
    )


def run():
    raw = inputs()
    data = dataset(raw, np.ones(len(raw[0]), bool))
    row = json.loads(regular(HERE / "polished.json"))["all"]
    result = decompose(data, row)
    return result
