"""Projection diagnostics. Every persisted quantity is aggregate."""

from collections import Counter
from decimal import Decimal as D
from itertools import combinations
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from common import regular, require
from reference import a
from readers import HD, NPZ, masks, first_eligible, rounded_masks
from fixed import project
from experiment3 import marginal, covariance, independent_space, compressed, cardinal


_inputs = None


def load_data():
    require(_inputs is not None, "select an input directory")
    return project(regular(_inputs / HD, 1 << 20), regular(_inputs / NPZ, 34 << 20))


def metric_bounds(p, c):
    # Numerical positive-definiteness certificate. Infinity norms convert to 2-norm by symmetry.
    def norm(a):
        return float(np.linalg.norm(a, ord=np.inf))

    n = len(p)
    u = cholesky(p)
    inv = solve_triangular(u, np.eye(n))
    gram = norm(p - u.T @ u) + 2e-12 * norm(u.T) * norm(u)
    res = norm(u @ inv - np.eye(n)) + 2e-12 * norm(u) * norm(inv)
    require(res < 0.01, "factor solve")
    lower = (1 - res) ** 2 / (n * norm(inv) ** 2) - gram
    require(lower > 0, "metric verification")
    defect = norm(p @ c - np.eye(n)) + 2e-12 * norm(p) * norm(c)
    require(defect < 1e-4, "inverse accuracy")
    lo = (1 - defect) / norm(c)
    require(lo > 0, "inverse lower bound")
    return dict(
        gram=gram,
        residual=res,
        first_floor=lower,
        inverse_residual=defect,
        refined_floor=lo,
        norm=norm(p),
        cond_upper=norm(p) / lo,
        covariance_sd_range=[np.sqrt(c.diagonal().min()), np.sqrt(c.diagonal().max())],
    )


def repeated(ids, z, h, c):
    group = {}
    for i, t in enumerate(ids):
        group.setdefault(t, []).append(i)
    counts = Counter(map(len, group.values()))
    pair = [ab for v in group.values() for ab in combinations(v, 2)]

    def stats(pairs):
        if not pairs:
            return None
        i, j = np.array(pairs).T
        r = c[i, j] / np.sqrt(c[i, i] * c[j, j])
        return dict(
            median=float(np.median(r)),
            above_point_two=int(sum(r > 0.2)),
            positive=int(sum(r > 0)),
            above_point_five=int(sum(r > 0.5)),
        )

    return dict(
        keys=len(group),
        multiplicities=dict(sorted(counts.items())),
        pairs=len(pair),
        equal_z=sum(z[i] == z[j] for i, j in pair),
        equal_obs=sum(h[i] == h[j] for i, j in pair),
        unequal_groups=sum(len(set(z[j] for j in g)) > 1 for g in group.values()),
        correlation=stats(pair),
        shifted=stats([((i + 1) % len(z), (j + 1) % len(z)) for i, j in pair]),
    )


def all_masks(ids, z):
    keep = masks(z)
    first = first_eligible(ids, keep["all"])
    if not np.array_equal(keep["all"], first):
        keep["first"] = first
    for direction, variants in rounded_masks(z).items():
        for name, mask in variants.items():
            if not any(np.array_equal(mask, m) for m in keep.values()):
                keep[name + str(direction)] = mask
    return keep


def check():
    ids, z, h, p = load_data()
    c = covariance(p)
    a.moments()
    a.normal_check()
    out = dict(
        frames_different=sum(i != j for i, j in zip(z, h, strict=True)),
        n=len(z),
        metric=metric_bounds(p, c),
        repeats=repeated(ids, z, h, c),
        cuts={},
        boundary={},
    )
    for t in map(D, ["0", ".0233", ".10", ".85", "2.4"]):
        out["boundary"][str(t)] = dict(
            exact=z.count(t),
            near=sum(abs(v - t) <= D(5).scaleb(v.as_tuple().exponent - 1) for v in z),
        )
    for key, k in all_masks(ids, z).items():
        y = np.array(z, float)[k]
        d = c[np.ix_(k, k)]
        w = marginal(p, k)
        residual = np.linalg.norm(w @ d - np.eye(len(d)), ord=np.inf)
        require(residual < 1e-7, "marginal disagreement")
        row = np.flatnonzero(k)
        require(len(y) == len(row) and np.all(y > 0) and np.all(y <= 2.4), "range")
        exact = [z[i] for i in row]
        s = compressed(w, exact)
        v = independent_space(d, exact)
        require(s.shape == v.shape, "spline rank")
        # Both are orthonormal in d. Compare principal angles and recovery.
        overlap = s @ d @ v.T
        agreement = np.linalg.norm(overlap.T @ overlap - np.eye(len(v)), ord=np.inf)
        x = cardinal(y)
        error = np.max(abs(d @ s.T @ (s @ x) - x))
        require(agreement < 1e-7 and error < 1e-7, "basis mismatch")
        groups = np.array(ids)
        outside = set(groups[~k])
        counts = set(groups[k])
        off = len(set(y) - {0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.33})
        out["cuts"][key] = dict(
            n=len(y),
            omitted=len(z) - len(y),
            distinct=len(set(y)),
            unique_keys=len(counts),
            split=len(outside & counts),
            distinct_off_acoustic=off,
            rank=len(s),
            rank_error=agreement,
            recovery_error=error,
            above_last=int(sum(y > 2.2622599999999995)),
            inverse_check=residual,
            wrong_precision_norm=float(np.linalg.norm(w - p[np.ix_(k, k)], ord=np.inf)),
        )
    return out
