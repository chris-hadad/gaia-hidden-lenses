"""How many units of residual variance must be nonlocal?

Solve a block semidefinite problem in correlation units. The endpoint
checks use the original supplied precision and do not assume convergence.
"""

from itertools import combinations
from fractions import Fraction
import numpy as np
from scipy import linalg as la
from scipy.linalg.lapack import dpotri

from contrast import sym, norm
from common import require


def blocks(keys):
    d = {}
    for j, k in enumerate(keys):
        d.setdefault(k, []).append(j)
    return [np.array(v, int) for v in d.values() if len(v) > 1]


class Coordinates:
    """Upper triangle variables within each key, in the original row order."""

    def __init__(self, keys):
        self.n = len(keys)
        self.blocks = blocks(keys)
        dots = [edge for b in self.blocks for edge in combinations(b, 2)]
        self.i, self.j = np.array(dots, int).reshape(-1, 2).T

    def fill(self, vec):
        d = np.diag(vec[: self.n])
        d[self.i, self.j] = d[self.j, self.i] = vec[self.n :]
        return d

    def pull(self, m):
        return np.r_[m.diagonal(), 2 * m[self.i, self.j]]

    def hessian(self, m):
        i, j, n = self.i, self.j, self.n
        result = np.empty((n + len(i),) * 2)
        result[:n, :n] = m * m
        result[:n, n:] = 2 * m[:, i] * m[:, j]
        result[n:, :n] = result[:n, n:].T
        cross = m[np.ix_(i, j)]
        result[n:, n:] = 2 * (m[np.ix_(i, i)] * m[np.ix_(j, j)] + cross * cross.T)
        return result

    def local(self, d):
        diag = d.diagonal()
        if min(diag) <= 0:
            raise la.LinAlgError("local sign")
        inv = np.diag(1 / diag)
        ld = np.log(diag).sum()
        for k in self.blocks:
            idx = np.ix_(k, k)
            chol = la.cholesky(d[idx])
            ld += 2 * np.log(chol.diagonal()).sum() - np.log(diag[k]).sum()
            inv[idx] = la.cho_solve((chol, False), np.eye(len(k)))
        return ld, sym(inv)


LEVELS = (0.50, 0.125, 0.03, 0.0075, 0.002, 0.0005, 0.000125, 0.000032, 0.000008)


def search(c, r, keys, levels=LEVELS, verbose=False):
    """Adapt the earlier two-cone barrier to a full residual precision objective."""
    scale = np.sqrt(c.diagonal())
    units = np.outer(scale, scale)
    cov = c / units
    target = r * units
    sub = Coordinates(keys)
    n = len(keys)
    # Conservative interior at 1/2 of the inverse row-sum lower bound.
    d = np.eye(n) / 2272 / units
    objective = sub.pull(target)

    def value(d, mu):
        ld, inv = sub.local(d)
        u = la.cholesky(cov - d, lower=True, check_finite=False)
        # Coefficients of the symmetric objective include both off-diagonal copies.
        score = target.diagonal() @ d.diagonal() + 2 * (
            target[sub.i, sub.j] @ d[sub.i, sub.j]
        )
        return -score - mu * (2 * np.log(u.diagonal()).sum() + ld), inv, u

    require(len(levels) and min(levels) > 0, "path")
    steps = []
    for mu in levels:
        obj, inv, u = value(d, mu)
        for it in range(35):
            gram, rc = dpotri(u, lower=True)
            require(rc == 0, "inverse")
            g = np.tril(gram) + np.tril(gram, -1).T
            grad = sub.pull(g - inv) - objective / mu
            hess = sub.hessian(g) + sub.hessian(inv)
            eq = np.sqrt(hess.diagonal())
            hess /= np.outer(eq, eq)
            hess.flat[:: len(hess) + 1] += 1e-12
            t = la.cholesky(hess, lower=True)
            x = la.cho_solve((t, True), -grad / eq) / eq
            dec = float(-grad @ x)
            require(dec >= 0, "descent")
            if dec < 1e-7:
                break
            delta = sub.fill(x)
            for back in range(30):
                h = 2.0**-back
                try:
                    cost, local, factor = value(d + h * delta, mu)
                except la.LinAlgError:
                    continue
                if cost <= obj - 0.01 * h * mu * dec:
                    d += h * delta
                    obj, inv, u = cost, local, factor
                    break
            else:
                break
        if verbose:
            print("barrier", mu, it + 1, dec, flush=True)
        steps.append(it + 1)
    z = la.solve_triangular(u, np.eye(n), lower=True).T * (np.sqrt(mu) / scale[:, None])
    return d * units * (1 - 2e-7), z, steps


def exact_positive(a):
    require(len(a) <= 4 and np.array_equal(a, a.T), "short symmetric block")
    v = np.asarray([[Fraction(float(x)) for x in row] for row in a], object)
    while len(v):
        if v[0, 0] <= 0:
            return False
        v = v[1:, 1:] - np.outer(v[1:, 0], v[0, 1:]) / v[0, 0]
    return True


def row(x):
    return float(la.norm(x, np.inf))


def audit(p, c, r, rank, charge, keys, d, z):
    """Verify support, positive primal, Gram dual, trace price and both metrics."""
    n = len(p)
    require(
        n <= 2884
        and p.shape == c.shape == r.shape == d.shape == z.shape == (n, n)
        and len(keys) == n
        and 0 < rank <= n
        and 0 < charge < 1.1e-4
        and np.array_equal(r, r.T)
        and np.array_equal(d, d.T)
        and np.all(np.isfinite(z))
        and row(c) < 8.17
        and row(p) < 1136
        and row(d) < 8.17
        and max(abs(r.diagonal())) < 1200,
        "objective domain",
    )
    # Reconstruct groups in a different order from the search.
    order = np.argsort(keys, kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(keys[order])) + 1)
    count = np.count_nonzero(d)
    correction = 0.0
    for k in groups:
        a = d[np.ix_(k, k)]
        count -= np.count_nonzero(a)
        require(exact_positive(a), "local covariance")
        zz = sym(z[k] @ z[k].T)
        base = r[np.ix_(k, k)]
        gap = zz - base
        guard = 1e-10 * (norm(zz) + norm(base) + 1.0)
        repair = max(0.0, -float(la.eigvalsh(gap)[0]))
        require(exact_positive(gap + (repair + guard) * np.eye(len(k))), "local dual")
        correction += (repair + 2 * guard) * sum(c.diagonal()[k])
    require(count == 0, "nonlocal primal")

    # First certificate for a small contraction of D.
    root = la.cholesky(c - d, lower=True)
    defect = row(c - d - root @ root.T) + 2e-12 * (
        row(c) + row(d) + row(root) * row(root.T)
    )
    scale = 1 + 2e-8 + 1136 * defect + 1e-9
    require(scale < 1.00001, "covariance test")
    # Independent certificate via the supplied precision and a short residual.
    chol = np.linalg.cholesky(p)
    dg = row(p - chol @ chol.T) + 2e-12 * row(chol) * row(chol.T)
    check = 1.000001 * np.eye(n) - sym(chol.T @ (d @ chol))
    w = la.cholesky(check, lower=True)
    absolute = float(np.max(abs(chol).T @ (abs(d) @ abs(chol).sum(axis=1))))
    error = (
        row(check - w @ w.T) + 6e-12 * (1 + absolute + row(w) * row(w.T)) + dg * row(d)
    )
    require(dg < 4e-8 and error < 8e-6, "precision test")

    # Both directions give the same trace, without evaluating a full inverse twice.
    trace = float(np.sum(np.sum(z**2, axis=0)))
    cost = float(np.sum(np.sum(z * (c @ z), axis=0)))
    v = la.solve_triangular(chol, z, lower=True)
    alt = norm(v) ** 2
    res = norm(z - chol @ v) + 2e-12 * norm(chol) * norm(v)
    orig = float(np.sum(np.sum(r * d, axis=1)))
    require(
        trace < 2e6
        and res < 0.00001
        and 0 < alt < 4000
        and 0 < cost < 4000
        and abs(alt - cost) < 0.0001
        and norm(r) < 1e5
        and norm(d) < 100,
        "dual transport",
    )
    # Pay the R error once, using tr(PD) <= n. Corrections are diagonal.
    dual = max(
        (cost + 0.0002 + float(correction)) / (1 - 2e-8),
        alt + 0.007 + float(correction) / (1 - 2e-8),
    )
    feasible = (orig - 0.00005) / 1.00001
    lower = max(0.0, rank - dual - charge * n)
    upper = min(float(rank), rank - feasible + charge * n)
    require(0 <= lower <= upper <= rank, "trace order")
    return dict(
        lower=lower,
        upper=upper,
        dual_cost=cost,
        other_cost=alt,
        correction=float(correction),
        local=orig,
        blocks=len(groups),
        coordinates=int((n + np.count_nonzero(d)) // 2),
        covariance_factor=scale,
        precision_error=error,
        solve_error=res,
        projection_price=charge * n,
        dual_trace=trace,
    )


def solve(p, c, r, rank, charge, keys, levels=LEVELS, verbose=False):
    d, z, steps = search(c, r, keys, levels, verbose)
    record = audit(p, c, r, rank, charge, keys, d, z)
    if verbose:
        print("verified trace", record, "iterations", steps, flush=True)
    return d / 1.00001, record
