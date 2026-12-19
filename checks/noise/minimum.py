"""Bound the smallest common fraction in one fixed contrast. Proposals need not converge."""

from itertools import combinations
import numpy as np
from scipy.linalg import cholesky, cho_solve, solve_triangular
from scipy.linalg.lapack import dpotri

from model import shape, sym, infinity
from common import require


class Blocks:
    def __init__(self, keys):
        self.n = len(keys)
        self.rep = shape(keys)
        edges = np.array([p for g in self.rep for p in combinations(g, 2)], int)
        self.a, self.b = edges.reshape(-1, 2).T

    def unpack(self, x):
        a, b, n = self.a, self.b, self.n
        m = np.diag(x[:n])
        m[a, b] = m[b, a] = x[n:]
        return m

    def grad(self, m):
        return np.r_[m.diagonal(), 2 * m[self.a, self.b]]

    def hess(self, m):
        a, b, n = self.a, self.b, self.n
        h = np.empty((n + len(a),) * 2)
        h[:n, :n] = m * m
        h[:n, n:] = 2 * m[:, a] * m[:, b]
        h[n:, :n] = h[:n, n:].T
        cross = m[np.ix_(a, b)]
        h[n:, n:] = 2 * (m[np.ix_(a, a)] * m[np.ix_(b, b)] + cross * cross.T)
        return h

    def local(self, m):
        d = m.diagonal()
        if d.min() <= 0:
            raise np.linalg.LinAlgError("local variance")
        w = np.diag(1.0 / d)
        cost = np.log(d).sum()
        for g in self.rep:
            block = m[np.ix_(g, g)]
            fact = cholesky(block, lower=True, check_finite=False)
            cost += 2 * np.log(fact.diagonal()).sum() - np.log(d[g]).sum()
            w[np.ix_(g, g)] = np.linalg.inv(block)
        return float(cost), w


def propose(c, v, keys, levels, limit=32, verbose=False):
    """Use log barriers for both positive matrices. Only the final bounds are relied on."""
    block = Blocks(keys)
    scale = np.sqrt(c.diagonal())
    a = c / np.outer(scale, scale)
    q = scale * v
    g = np.outer(q, q)
    d = np.eye(len(c)) * 0.10
    history = []
    last = None

    def evaluate(base, mu):
        value, local = block.local(base)
        r = cholesky(a - base, lower=True, check_finite=False)
        obj = -float(q @ base @ q) - mu * (value + 2 * np.log(r.diagonal()).sum())
        return obj, r, local

    def full(r):
        inverse, ok = dpotri(r, lower=True)
        require(ok == 0, "inverse")
        return np.tril(inverse) + np.tril(inverse, -1).T

    require(len(levels) > 0 and min(levels) > 0, "positive barriers")
    for mu in levels:
        ridge = 0.0
        obj, r, local = evaluate(d, mu)
        for i in range(limit):
            inv = full(r)
            grad = block.grad(inv - local - g / mu)
            h = block.hess(inv) + block.hess(local)
            # A badly scaled Hessian can lose definiteness in a narrow cone.
            # Equilibrate and damp the search direction. No modified
            # covariance or Hessian enters the primal or dual check.
            diag = np.sqrt(h.diagonal())
            require(np.all(np.isfinite(diag)) and min(diag) > 0, "equilibration")
            h /= np.outer(diag, diag)
            for penalty in (1e-11, 1e-8, 1e-5, 1e-2):
                try:
                    ridge = max(penalty, ridge)
                    fact = cholesky(
                        sym(h) + penalty * np.eye(len(h)),
                        lower=True,
                        check_finite=False,
                    )
                    break
                except np.linalg.LinAlgError:
                    continue
            else:
                raise ValueError("search Hessian")
            step = cho_solve((fact, True), -grad / diag, check_finite=False) / diag
            dec = float(-step @ grad)
            if dec < 1.0e-7:
                break
            move = block.unpack(step)
            for j in range(28):
                # Stay inside both cones even when a step lands on a
                # numerically singular face. Take full local Newton steps.
                amount = (1.0 if dec <= 0.16 else 0.88) * 2.0 ** (-j)
                now = d + amount * move
                try:
                    if dec > 0.16:
                        edge = d + amount / 0.88 * move
                        block.local(edge)
                        cholesky(a - edge, lower=True, check_finite=False)
                    trial, factor, loc = evaluate(now, mu)
                except np.linalg.LinAlgError:
                    continue
                if trial <= obj - 0.01 * amount * mu * dec:
                    obj, r, local, d = trial, factor, loc, now
                    break
            else:
                break
        cur = float(1 - q @ d @ q)
        dual = float(mu * np.sum(inv * a))
        history.append(
            dict(
                mu=float(mu),
                iterations=i + 1,
                decrement=dec,
                damping=ridge,
                unadjusted=cur,
                price=dual,
            )
        )
        if verbose:
            print(history[-1], flush=True)
        if dec > 0.1 and last is not None:
            mu, r, d = last
            break
        last = mu, r, d
    # A factor for the proposed dual, with scaling removed.
    z = np.sqrt(mu) * solve_triangular(r, np.eye(len(r)), lower=True).T / scale[:, None]
    return d * np.outer(scale, scale) * (1.0 - 1e-8), z, history


def certify(c, v, keys, d, z, inverse_error=2.0e-8):
    """Evaluate a feasible block covariance and a Gram dual, regardless of the optimizer."""
    n = len(c)
    require(
        n <= 2884
        and np.isfinite(z).all()
        and z.shape == (n, n)
        and np.array_equal(d, d.T)
        and np.array_equal(c, c.T)
        and np.all(d[keys[:, None] != keys[None, :]] == 0)
        and np.max(abs(d)) < 5
        and infinity(c) < 8.17
        and 0.9999999 < v @ c @ v < 1.0000001
        and v @ v < 1137,
        "certificate domain",
    )
    rep = shape(keys)
    floor = min(
        [float(d.diagonal().min())]
        + [float(np.linalg.eigvalsh(d[np.ix_(g, g)])[0]) for g in rep]
    )
    require(floor > 1e-10, "local positivity")
    t = cholesky(c - d, lower=True)
    # Bound the negative part of the residual from the computed Gram.
    err = infinity(c - d - t @ t.T) + 2e-12 * (
        infinity(c) + infinity(d) + infinity(t) * infinity(t.T)
    )
    factor = 1 + inverse_error + 1136 * err + 1e-9
    upper = 1 - (float(v @ d @ v) - 1e-7) / (factor * 1.000001)
    # Any Gram has nonnegative eigenvalues. Enforce its diagonal-block inequalities
    # for all singletons and by a separate small eigensolve on every repeated key.
    trace = float(np.sum(np.sum(z * z, axis=0)))
    require(trace < 1150, "dual trace")
    zz = z @ z.T
    gaps = zz - np.outer(v, v)
    bad = np.maximum(0.0, -gaps.diagonal())
    for rows in rep:
        bad[rows] = max(0.0, -np.linalg.eigvalsh(gaps[np.ix_(rows, rows)])[0])
    # Roundoff of short matrices scales with each block, not with all n rows.
    cost = float(np.sum(np.sum(z * (c @ z), axis=0)))
    extra = float(bad @ c.diagonal())
    penalty = 5e-10 * (trace + float(v @ v)) * float(c.diagonal().max()) * 4
    require(max(cost + extra, 0.0) < 2 and cost > 0, "dual price")
    lower = 1 - (cost + extra + penalty + 1e-7) / ((1 - inverse_error) * 0.999999)
    require(lower <= upper, "duality")
    return dict(
        lower=lower,
        upper=upper,
        gap=upper - lower,
        correction=extra,
        allowance=penalty,
        scale=factor,
        trace=trace,
        local_floor=floor,
        gram_row_error=err,
        objective=cost,
    )


LEVELS = (
    2.0e-4,
    0.000105,
    5.5e-5,
    3.0e-5,
    1.7e-5,
    1.0e-5,
    6.0e-6,
    3.6e-6,
    2.16e-6,
    1.296e-6,
    7.8e-7,
    4.7e-7,
    2.8e-7,
    1.7e-7,
    1.0e-7,
    6.0e-8,
    3.6e-8,
    2.2e-8,
    1.3e-8,
    7.8e-9,
    4.7e-9,
    2.8e-9,
)


def solve(c, keys, q, p, verbose=False):
    from independent_bound import check

    # Match the joint certificate. Array alignment can change the last
    # bit of a dot product and thus the path near a singular boundary.
    unit = round(float(np.sqrt(q @ c @ q)), 11)
    v = q / unit
    d, z, history = propose(c, v, keys, LEVELS, verbose=verbose)
    answer = certify(c, v, keys, d, z)
    separate = check(p, c, v, keys, d, z)
    return dict(unit=unit, certificate=answer, history=history, independent=separate)
