"""Round contrasts on the original survey supports and check exact shape signs."""

from decimal import Decimal, localcontext
import numpy as np
from scipy.optimize import nnls
from common import require
from algebra import Residual


def rounded(score, x, unit=10**9):
    v = np.rint(score * unit).astype(np.int64)
    for col in x.T:
        k = np.argmax(np.where(col, abs(score), -1.0))
        v[k] -= v[col > 0].sum()
    require(
        abs(v).sum() < 2000 * unit and not np.any(x.astype(np.int64).T @ v), "centering"
    )
    return v


def prefix(z, v, pivot=0.20, mode="A"):
    order = np.argsort(z, kind="stable")
    x, j = np.unique(z[order], return_index=True)
    Y = np.add.reduceat(v[order], j, axis=0)
    early = x <= pivot
    A = 0.28 * (1 + x) ** 3 + 0.00009 * (1 + x) ** 4 - 0.0013
    if mode == "width":
        A = x
    return np.cumsum(Y[early]), -np.cumsum((Y / A)[~early][::-1])


def repair(z, x, p, raw, slack=0.00015, mode="A"):
    """Active constraints only. The final signed integer sums decide admissibility."""
    t = np.unique(z)
    early = t <= 0.20
    nodes = np.r_[t[early], t[~early][::-1]]
    A = 0.28 * (1 + z) ** 3 + 0.00009 * (1 + z) ** 4 - 0.0013
    if mode == "width":
        A = z
    active = set()
    score = raw.copy()
    profiled = Residual(p, x)
    for turn in range(30):
        cap = np.concatenate(prefix(z, score, mode=mode))
        bad = [
            int(i)
            for i in np.argsort(cap)[:20]
            if cap[i] < slack * 0.7 and int(i) not in active
        ]
        if not bad:
            break
        active.update(bad)
        R = np.array(
            [
                np.asarray(z <= nodes[j], float)
                if nodes[j] <= 0.2
                else -(z >= nodes[j]).astype(float) / A
                for j in sorted(active)
            ]
        )
        image = profiled.apply(R.T)[0]
        gram = R @ image
        u = np.linalg.cholesky(0.5 * (gram + gram.T) + np.eye(len(R)) * 1.0e-8)
        target = np.linalg.solve(u, slack - R @ raw)
        coef = nnls(u.T, target, maxiter=10 * len(R) + 50)[0]
        score = raw + image @ coef
    return score, len(active)


def exact_signs(z, s):
    v = np.rint(s * 1.0e9).astype(np.int64)
    require(
        np.max(abs(s - v / 1.0e9)) < 1.0e-12 and abs(v).sum() < 1500 * 10**9,
        "score scale",
    )
    sums = {}
    for t, a in zip(z, v, strict=True):
        key = round(float(t) * 100000)
        require(t == key / 100000 and key > 0, "redshift grid")
        sums[key] = sums.get(key, 0) + int(a)
    early = 0
    # Verify all strict suffixes by directed down-rounding of the rational sum.
    with localcontext() as ctx:
        ctx.prec = 50
        ctx.rounding = "ROUND_FLOOR"
        late = Decimal(0)
        for key in sorted(sums, reverse=True):
            if key > 20000:
                late += Decimal(-sums[key]) / Decimal(key)
                require(late >= 0, "late sign")
    for key in sorted(sums):
        early += sums[key]
        require(early >= 0, "prefix")
    require(early == 0, "intercept")
