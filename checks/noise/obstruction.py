"""Descriptive lower bounds on any fit to a separated rectangle. No new fitted ranks."""

import numpy as np
from scipy.linalg import svd
from model import infinity
from blocks import folds, indices, ANCHORS
from common import require

TRIALS = (10, 35, 38, 39, 40, 41, 45, 64, 96, 128)
COV_PAD = 2.0e-7


def bounds(mat, ranks=TRIALS, absolute=COV_PAD, full=True):
    """Compute only invariant distances to rank caps. No directions retained."""
    size = float(np.linalg.norm(mat))
    require(
        size > 0
        and len(mat) > 0
        and max(mat.shape) <= 2884
        and np.all(np.isfinite(mat)),
        "rank domain",
    )
    n = min(mat.shape)
    u, s, v = svd(mat, full_matrices=False, lapack_driver="gesdd")
    if full:
        other = svd(mat.T, compute_uv=False, lapack_driver="gesvd")
        diff = float(max(abs(s - other)) / size)
    else:
        diff = None
    gram = max(infinity(u.T @ u - np.eye(n)), infinity(v @ v.T - np.eye(n)))
    err = float(np.linalg.norm(mat - (u * s) @ v) / size)
    require(
        (diff is None or diff < 1e-10)
        and gram < 1.0e-10
        and err < 1.0e-10
        and 0 <= min(s)
        and np.all(np.diff(s) <= 0),
        "spectrum residual",
    )
    pad = absolute + 1e-8 * size
    targets = {}
    for k in ranks:
        if k >= n:
            continue
        tail = float(np.linalg.norm(s[k:]))
        fro = max(0.0, (1 - 1e-8) * tail - pad)
        targets[str(k)] = dict(
            singular=float(s[k]),
            operator_floor=max(0.0, (1 - 1e-8) * float(s[k]) - pad),
            tail=tail,
            relative=tail / size,
            fro_floor=fro,
            relative_floor=fro / (size + pad),
        )
    return dict(
        dim=list(mat.shape),
        size=size,
        gram=gram,
        defect=err,
        agreement=diff,
        ranks=targets,
        pad=pad,
        floor_count=int(np.sum((1 - 1e-8) * s > pad)),
    )


def run(data, c):
    keys, _, z, _, p = data
    nk = len(np.unique(keys))
    late = np.array(z, float) > 0.10
    unique = np.bincount(keys)[keys] == 1
    f = folds(keys)
    h, k = indices(f, (0,)), indices(f, (1,))
    a, b = [indices(f, g) for g in ANCHORS[-1]]
    w = indices(f, (0, 2, 4, 6, 8))
    y = indices(f, (1, 3, 5, 7, 9))
    norm = float(np.linalg.norm(c))
    require(
        norm < 9.5
        and len(keys) == 2884
        and nk == 2742
        and p.shape == c.shape
        and not set(keys[w]) & set(keys[y]),
        "scale or overlap",
    )

    def pair(i, j):
        require(not set(keys[i]) & set(keys[j]), "overlap")
        return dict(c=bounds(c[np.ix_(i, j)]), p=bounds(p[np.ix_(i, j)], absolute=0.0))

    out = dict(
        total_fro=norm, held=pair(h, k), training=pair(a, b), bipartition=pair(w, y)
    )
    cuts = {}
    for label, first, second in (
        ("above", late, late),
        ("below_or_at", ~late, ~late),
        ("mixed", ~late, late),
        ("singletons", unique, unique),
    ):
        if label == "mixed":
            left, right = np.flatnonzero(first), np.flatnonzero(second)
        else:
            left, right = w[first[w]], y[second[y]]
        require(not set(keys[left]) & set(keys[right]), "mask")
        cuts[label] = bounds(c[np.ix_(left, right)], (40, 128), full=False)
    out["auxiliary"] = cuts
    # If a single exact off-block were rounded only once to nearest
    # with unit roundoff u, the exact Frobenius change would be <= u/(1-u)
    # times the rounded Frobenius norm (plus a subnormal allowance).
    return out
