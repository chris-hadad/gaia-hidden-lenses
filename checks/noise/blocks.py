"""Cross-block prediction. Training functions see no entry in either target block."""

import numpy as np
from scipy.linalg import svd

from common import require

SEED = 612192026
# Two disjoint sets of anchors and the predeclared main fit using both.
ANCHORS = (((2, 3), (4, 5)), ((6, 7), (8, 9)), ((2, 3, 6, 7), (4, 5, 8, 9)))
GRID = (1, 5, 10, 20, 24, 30, *range(34, 46), 50, 64, 96, 128)


def folds(keys, seed=SEED):
    n = len(np.unique(keys))
    require(
        n >= 10 and np.array_equal(np.unique(keys), np.arange(n)), "partition codes"
    )
    perm = np.random.Generator(np.random.PCG64(seed)).permutation(n)
    return (perm % 10)[keys]


def indices(fold, which):
    return np.flatnonzero(np.isin(fold, which))


def disjoint(keys, *arms):
    used = set()
    for arm in arms:
        a = set(keys[arm])
        require(
            a and not used.intersection(a) and len(arm) == len(set(arm)),
            "overlapping anchors",
        )
        require(np.count_nonzero(np.isin(keys, list(a))) == len(arm), "split key")
        used.update(a)


def sample(c, keys, fold, spec):
    h, k, a, b = (indices(fold, w) for w in ((0,), (1,), *spec))
    disjoint(keys, h, k, a, b)

    def sub(i, j):
        return c[np.ix_(i, j)].copy()

    # No within-H, within-K, H-by-K, or K-by-H entries.
    return sub(a, b), sub(h, b), sub(a, k), sub(k, b), sub(a, h)


def inverse_frame(m, alternate=False):
    if alternate:
        v, s, ut = svd(m.T, full_matrices=False, lapack_driver="gesvd")
        return ut.T, s, v.T
    return svd(m, full_matrices=False, lapack_driver="gesdd")


def choose(s, band=(24, 64), default=40):
    lo, hi = band
    require(0 < lo <= default <= hi < len(s) and s[0] > 0, "training rank range")
    # Choose only on the main training matrix. Treat directions below
    # the numerical floor as absent for this calculation, never exactly zero.
    floor = 1e-11 * s[0]
    n = int(np.sum(s > floor))
    v = np.maximum(s, floor)
    gap = v[lo - 1 : hi] / v[lo : hi + 1]
    k = int(np.argmax(gap))
    r = min(n, lo + k if gap[k] >= 8 else default)
    return r, dict(gap=float(gap[k]), after=lo + k, resolved=n)


def summary(s, ranks):
    return dict(
        scale=float(s[0]),
        counts={
            str(k): int(np.sum(s > 10.0 ** (-k) * s[0]))
            for k in (3, 5, 7, 9, 11, 13, 15)
        },
        at_rank={
            str(k): [float(s[k - 1]), float(s[k]), float(np.linalg.norm(s[k:]))]
            for k in ranks
            if 0 < k < len(s)
        },
    )


def coordinates(svd_fit, x, y, r):
    u, s, vt = svd_fit
    require(0 < r <= len(s) and s[r - 1] > 1e-11 * s[0], "unresolved inverse")
    return x @ vt[:r].T, s[:r], u[:, :r].T @ y


def completion(fit, x, y, r):
    a, s, b = coordinates(fit, x, y, r)
    return (a / s) @ b


def forecast(parts, r, grid=GRID, fit=None):
    m, hb, ak, kb, ah = parts
    if fit is None:
        fit = inverse_frame(m)
    s = fit[1]
    ranks = sorted(set(grid) | {r})
    supported = [k for k in ranks if 0 < k < len(s) and s[k - 1] > 1e-11 * s[0]]
    rows = {}
    if supported:
        a, sv, b = coordinates(fit, hb, ak, max(supported))
        for k in supported:
            rows[k] = (a[:, :k] / sv[:k]) @ b[:k]
    more = {}
    if r in rows:
        more["opposite"] = completion(fit, kb, ah, r).T
        other = inverse_frame(m, True)
        more["second_svd"] = completion(other, hb, ak, r)
    return rows, more, summary(s, ranks)


def blind(samples, band=(24, 64), default=40, grid=GRID):
    # Inputs have already been copied without either target. Fix all forecasts
    # before asking for the value to be compared.
    fit = inverse_frame(samples[-1][0])
    r, selection = choose(fit[1], band, default)
    out = [
        forecast(t, r, grid, fit if i == len(samples) - 1 else None)
        for i, t in enumerate(samples)
    ]
    return r, selection, out


def error(pred, truth):
    diff = pred - truth
    size = float(np.linalg.norm(truth))
    require(diff.size > 0 and np.isfinite(diff).all(), "prediction support")
    return dict(
        relative=float(np.linalg.norm(diff) / size) if size else None,
        rms=float(np.linalg.norm(diff) / np.sqrt(diff.size)),
        max_abs=float(np.max(abs(diff))),
    )


def score(c, keys, fold, prepared):
    r, selection, frames = prepared
    h, k = indices(fold, (0,)), indices(fold, (1,))
    truth = c[np.ix_(h, k)]
    base = error(np.zeros_like(truth), truth)
    reports = []
    honored = True
    for rows, more, info in frames:
        rec = dict(
            training=info, errors={str(k): error(x, truth) for k, x in rows.items()}
        )
        if r in rows:
            rec["orientations"] = {s: error(x, truth) for s, x in more.items()}
            rec["spread"] = {s: error(x, rows[r]) for s, x in more.items()}
            for item in [rec["errors"][str(r)], *rec["orientations"].values()]:
                honored &= (
                    item["relative"] is not None
                    and item["relative"] <= 1e-4
                    and item["max_abs"] <= 0.01 * base["rms"]
                )
        else:
            honored = False
        reports.append(rec)
    sizes = [(len(set(keys[fold == k])), int(np.sum(fold == k))) for k in range(10)]
    require(sum(n for n, _ in sizes) == len(set(keys)), "membership")
    return dict(
        rank=r,
        selection=selection,
        fold_sizes=sizes,
        n_entries=int(truth.size),
        zero=base,
        frames=reports,
        spread=[
            error(f[0][r], frames[-1][0][r])
            for f in frames[:-1]
            if r in f[0] and r in frames[-1][0]
        ],
        passed=bool(honored),
    )


def predict(c, keys, band=(24, 64), default=40, grid=GRID):
    fold = folds(keys)
    prepared = blind(
        [sample(c, keys, fold, spec) for spec in ANCHORS], band, default, grid
    )
    return score(c, keys, fold, prepared)


def binary_rank(a, prime=2147483647):
    """Exact minor lower bound for a binary64 submatrix via an odd prime."""
    require(
        a.ndim == 2 and np.all(np.isfinite(a)) and a.dtype == np.float64, "finite minor"
    )

    def residue(t):
        x, y = float(t).as_integer_ratio()
        return ((x % prime) * pow(y, -1, prime)) % prime

    mat = np.asarray([[residue(t) for t in row] for row in a], np.int64)
    k = 0
    for j in range(mat.shape[1]):
        nz = np.flatnonzero(mat[k:, j])
        if not len(nz):
            continue
        t = k + int(nz[0])
        mat[[k, t]] = mat[[t, k]]
        # Products of reduced residues are < 2**62. Reduce after every multiplication.
        mat[k, j:] = (mat[k, j:] * pow(int(mat[k, j]), -1, prime)) % prime
        mat[k + 1 :, j:] = (
            mat[k + 1 :, j:] - mat[k + 1 :, j, None] * mat[k, j:]
        ) % prime
        k += 1
    return k
