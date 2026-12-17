"""Marginal covariance and simultaneous nuisance removal."""

import numpy as np
from scipy.linalg import cholesky, solve_triangular, cho_solve
from common import require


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


def covariance(p):
    u = cholesky(p)
    c = cho_solve((u, False), np.eye(len(p)))
    return (c + c.T) / 2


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


def indicators(labels):
    _, g = np.unique(labels, return_inverse=True)
    return np.eye(g.max() + 1)[g]


def basis(groups, nearby=None):
    # Every label present. An extra binary step adds rank iff it splits some group.
    x = indicators(groups)
    if nearby is not None:
        require(np.isin(nearby, [0, 1]).all(), "binary step")
        splits = ((x.T @ nearby) > 0) & ((x.T @ (1.0 - nearby)) > 0)
        if np.any(splits):
            x = np.column_stack((x, nearby))
    return x


def check_rank(a, rank):
    norms = np.linalg.norm(a, axis=0)
    scaled = a[:, norms > 0] / norms[norms > 0]
    v = np.linalg.svd(scaled, compute_uv=False)
    require(
        np.all((v < 1e-10) | (v > 1e-7)) and int(sum(v > 1e-7)) == rank,
        "uncertain rank",
    )
    return None if rank == 0 else float(v[rank - 1])


class Residual:
    """Metric profiled over every offset together, with optional extra information."""

    def __init__(self, p, x, info=None):
        self.p = p
        self.x = x
        self.px = p @ x
        a = x.T @ self.px
        self.information = 0 if info is None else info
        # The event means alone need not identify every original indicator.
        # Hold any comparison that cannot resolve every submitted column.
        design = x
        if info is not None:
            v, u = np.linalg.eigh((info + info.T) / 2)
            mag = max(1.0, np.max(abs(v)))
            require(
                min(v) > -1e-11 * mag and np.all((v < 1e-11 * mag) | (v > 1e-8 * mag)),
                "extra rank",
            )
            ok = v > 1e-8 * mag
            design = np.vstack((x, np.sqrt(v[ok, None]) * u[:, ok].T))
        self.rank = x.shape[1]
        check_rank(design, self.rank)
        self.l = cholesky(a + self.information, lower=True)

    def apply(self, d):
        beta = -cho_solve((self.l, True), self.px.T @ d)
        return self.p @ d + self.px @ beta, beta

    def gram(self, d):
        return d.T @ self.apply(d)[0]


def two_ways(p, c, x, d):
    """Check by covariance whitening and an independent full set of observable differences."""
    from scipy.linalg import qr

    a = solve_triangular(cholesky(c, lower=True), np.column_stack((x, d)), lower=True)
    k = x.shape[1]
    floor = check_rank(a[:, :k], k)
    q = np.linalg.qr(a[:, :k])[0]
    v = a[:, k:] - q @ (q.T @ a[:, k:])
    first = v.T @ v
    # Pick k reference rows. Subtract the implied offset prediction in every other row.
    i = qr(x.T, mode="economic", pivoting=True)[2][:k]
    j = np.setdiff1d(np.arange(len(c)), i)
    coeff = np.linalg.solve(x[i].T, x[j].T).T
    require(np.array_equal(x[j] - coeff @ x[i], np.zeros_like(x[j])), "contrast")
    y = d[j] - coeff @ d[i]
    cross = coeff @ c[np.ix_(i, j)]
    r = c[np.ix_(j, j)] - cross - cross.T + coeff @ c[np.ix_(i, i)] @ coeff.T
    z = solve_triangular(cholesky(r, lower=True), y, lower=True)
    second = z.T @ z
    ref = Residual(p, x)
    error = max(
        np.max(abs(m - first))
        for m in [ref.gram(d), second, ref.gram(d + x @ np.ones((k, d.shape[1])))]
    )
    require(error < 1e-7 * (1 + np.max(abs(first))), "contrast metric")
    return dict(rank=k, remaining=len(c) - k, singular_floor=floor, error=float(error))


def edges(ids):
    # One star per key, with first eligible occurrence as root. Also count redundant pairs.
    first = {}
    j = []
    k = []
    for i, t in enumerate(ids):
        f = first.setdefault(t, i)
        if f != i:
            j.append(i)
            k.append(f)
    return np.array(list(first.values()), int), np.array(j, int), np.array(k, int)


def components(x, j, k):
    # Label graph, including components with no usable edges.
    a = x.argmax(axis=1)
    require(np.array_equal(np.eye(x.shape[1])[a], x), "one-hot graph")
    linked = np.arange(x.shape[1])
    for b, c in zip(a[j], a[k], strict=True):
        linked[linked == linked[b]] = linked[c]
    return linked


def repeat_blocks(c, x, ids):
    """A = unweighted key means. D = differences. Preserve conditional noise AND response."""
    from scipy.sparse import csr_matrix

    n = len(c)
    f, j, k = edges(ids)
    g = np.empty(n, int)
    g[f] = np.arange(len(f))
    g[j] = g[k]
    a = csr_matrix((1.0 / np.bincount(g)[g], (g, np.arange(n))), shape=(len(f), n))
    ca = a @ c
    v = a @ ca.T
    v = (v + v.T) / 2
    h = a @ x
    e = x[j] - x[k]
    de = c[j] - c[k]
    u = de[:, j] - de[:, k]
    r = ca[:, j] - ca[:, k]
    b = cho_solve((cholesky(u, lower=True), True), r.T).T
    cond = v - b @ r.T
    cond = (cond + cond.T) / 2
    t = h - b @ e
    info = e.T @ cho_solve((cholesky(u, lower=True), True), e)
    return f, j, k, v, h, u, e, r, b, cond, t, info


def repeat_equivalence(p, c, x, ids, d):
    # Check covariance factorization even for signals that differ within a key.
    f, j, k, v, h, u, e, r, b, cond, t, info = repeat_blocks(c, x, ids)
    edges_d = d[j] - d[k]
    mean = d[f].copy()
    idx = np.empty(len(c), int)
    idx[f] = np.arange(len(f))
    idx[j] = idx[k]
    bump = np.zeros_like(mean)
    np.add.at(bump, idx[j], edges_d)
    mean += bump / np.bincount(idx)[:, None]

    def white(v, y):
        return solve_triangular(cholesky(v, lower=True), y, lower=True)

    raw = np.column_stack([x, d])
    independent = np.vstack(
        (
            white(cond, np.column_stack([t, mean - b @ edges_d])),
            white(u, np.column_stack([e, edges_d])),
        )
    )
    err = np.max(abs(independent.T @ independent - raw.T @ p @ raw))
    graph = components(x, j, k)
    rank = x.shape[1] - len(set(graph))
    check_rank(e, rank)
    check_rank(white(u, e), rank)
    check_rank(info, rank)
    require(
        err < 1e-7 * (1 + np.max(abs(raw.T @ p @ raw))), "conditional decomposition"
    )
    return float(err)


def certify_means(p, ids, x, means, adjusted):
    """Prove both reduced nuisances retain all columns on the original binary precision."""
    from scipy.linalg import qr
    from fractions import Fraction

    # H copies a key value to rows. Mean and adjusted ranks equal ranks of H'X and H'PX.
    # Use floating QR to nominate a minor only, then verify it over a finite field.
    n = x.shape[1]
    f, j, k = edges(ids)
    require(np.array_equal(x, np.eye(n)[np.argmax(x, axis=1)]), "labels")
    prime = 2147483647
    out = []
    for approximate, weighted in ((means, False), (adjusted, True)):
        check_rank(approximate, n)
        choice = qr(approximate.T, pivoting=True, mode="economic")[2][:n]
        require(len(choice) == n, "missing minor")
        a = []
        for index in choice:
            same = np.flatnonzero(ids == ids[f[index]])
            row = [0] * n
            if weighted:
                for i in same:
                    for g, t in zip(np.argmax(x, axis=1), p[i], strict=True):
                        # Sum exactly before reducing the binary fraction modulo an odd prime.
                        row[g] += Fraction(float(t))
            else:
                for g in np.argmax(x[same], axis=1):
                    row[g] += 1
            a.append(
                [
                    (int(b.numerator) * pow(int(b.denominator), -1, prime)) % prime
                    for b in row
                ]
            )
        for i in range(n):
            r = next((r for r in range(i, n) if a[r][i]), None)
            require(r is not None, "uncertified nuisance minor")
            a[i], a[r] = a[r], a[i]
            inv = pow(a[i][i], -1, prime)
            for r in range(i + 1, n):
                m = a[r][i] * inv % prime
                a[r] = [(b - m * c) % prime for b, c in zip(a[r], a[i], strict=True)]
        out.append(n)
    return out
