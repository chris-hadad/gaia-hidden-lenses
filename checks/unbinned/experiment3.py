"""Linear information after marginal cuts and offset profiling. No source access at import."""

from bisect import bisect_right
from decimal import Decimal as D
from math import gcd
from functools import lru_cache
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.linalg import cholesky, solve_triangular, cho_solve

from common import require


@lru_cache(maxsize=1)
def grid():
    # Redshift knot locations only. See REFERENCES.md for the Union3.1 attribution.
    return tuple(
        map(
            D,
            [
                "0.05",
                "0.1",
                "0.15000000000000002",
                "0.2",
                "0.25",
                "0.3",
                "0.35000000000000003",
                "0.4",
                "0.45",
                "0.5",
                "0.55",
                "0.6000000000000001",
                "0.6500000000000001",
                "0.7000000000000001",
                "0.7500000000000001",
                "0.8",
                "0.8981381957937741",
                "0.9962763915875482",
                "1.0944145873813222",
                "1.2322444451875212",
                "1.3909612548337513",
                "2.2622599999999995",
            ],
        )
    )


def knots():
    return np.array(grid(), float)


def decimals(z):
    return tuple(t if isinstance(t, D) else D(str(t)) for t in z)


@lru_cache(maxsize=20)
def structure(z):
    # Three distinct points span all evaluations of a quadratic within one piece.
    # Use every sparse piece. Exact rank by integer elimination on scaled locations.
    t = grid()
    breaks = [(a + b) / 2 for a, b in zip(t[:-2], t[1:-1])]
    pieces = {}
    for x in sorted(set(min(v, t[-1]) for v in z)):
        points = pieces.setdefault(bisect_right(breaks, x), [])
        if len(points) < 3:
            points.append(x)
    den = 10 ** (-min(v.as_tuple().exponent for v in (*z, *breaks, t[-1])))

    def scale(x):
        n = int(x * den)
        require(D(n) / den == x, "exact scale")
        return n

    edges = list(map(scale, breaks))
    pivots = {}
    for pts in pieces.values():
        for x in map(scale, pts):
            r = [1, x, x * x] + [max(0, x - b) ** 2 for b in edges]
            for i in range(len(r)):
                if r[i] == 0:
                    continue
                if i not in pivots:
                    pivots[i] = r
                    break
                pivot = pivots[i]
                r = [pivot[i] * a - r[i] * b for a, b in zip(r, pivot, strict=True)]
                g = gcd(*r) or 1
                r = [v // g for v in r]
    return len(pivots)


def cardinal(z):
    t = knots()
    x = np.minimum(np.asarray(z, float), t[-1])
    b = make_interp_spline(np.r_[0, t], np.vstack([-np.ones(22), np.eye(22)]), k=2)(x)
    return np.column_stack((np.ones(len(z)), b))


def space(x, rank=None):
    if rank is not None:
        norms = np.linalg.norm(x, axis=0)
        x = x[:, norms > 0] / norms[norms > 0]
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    keep = s > 1e-10 * s[0]
    require(np.all((s < 1e-12 * s[0]) | (s > 1e-8 * s[0])), "ambiguous rank")
    require(rank is None or int(sum(keep)) == rank, "structural rank mismatch")
    return u[:, keep]


def marginal(precision, keep):
    require(
        precision.shape == (len(keep),) * 2 and keep.dtype == bool and keep.any(),
        "mask",
    )
    p = precision[np.ix_(keep, keep)]
    if not keep.all():
        d = precision[np.ix_(~keep, keep)]
        factor = cholesky(precision[np.ix_(~keep, ~keep)], lower=True)
        a = solve_triangular(factor, d, lower=True)
        p -= a.T @ a
    return p


def compressed(p, z):
    factor = cholesky(p, lower=False)
    q = space(factor @ cardinal(z), structure(decimals(z)))
    return q.T @ factor


def profile(a, d, e=0.0, step=None):
    """a whitens and optionally compresses. e is a per-side systematic radius."""
    y = a @ d
    one = a @ np.ones(len(d))
    u = one / np.linalg.norm(one)
    y = y - u * (u @ y)
    if step is None or not e:
        return y, 0.0
    x = a @ step
    x -= u * (x @ u)
    require(x @ x > 1e-16, "step indistinguishable from zero")
    move = np.clip(-(x @ y) / (x @ x), -2 * e, 2 * e)
    return y + move * x, move


def coupling(z):
    dec = decimals(z)
    low = np.array([v <= D(".1") for v in dec])
    middle = np.array([D(".35") < v <= D(".70") for v in dec])
    require(low.any() and middle.any(), "empty contrast")
    return low / low.sum() - middle / middle.sum()


def independent_space(c, z):
    # Equivalent space in a distinct quadratic truncated-power basis and metric.
    t = knots()
    x = np.minimum(np.asarray(z, float), t[-1])
    breaks = (t[:-2] + t[1:-1]) / 2
    raw = np.column_stack(
        (np.ones_like(x), x, x * x, np.maximum(x[:, None] - breaks, 0) ** 2)
    )
    factor = cholesky(c, lower=True)
    q = space(solve_triangular(factor, raw, lower=True), structure(decimals(z)))
    return solve_triangular(factor.T, q, lower=False).T


def covariance(p):
    u = cholesky(p)
    c = cho_solve((u, False), np.eye(len(p)))
    return (c + c.T) / 2
