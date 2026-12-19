"""Feasible primal and dual steps for the aggregate variance problem.

A proposal algorithm only. The independent certificate in trace_bound
applies to the original matrices, without any assumption of convergence.
"""

import numpy as np
from scipy import linalg as la
from scipy.linalg.lapack import dpotri
from scipy.sparse import csr_matrix
from common import require
from contrast import sym
from trace_bound import Coordinates, audit


def product_hessian(coords, u, v):
    """Restriction of H -> sym(u H v) to the admissible symmetric entries."""
    i, j, n = coords.i, coords.j, coords.n
    m = np.empty((n + len(i),) * 2)
    m[:n, :n] = u * v
    m[:n, n:] = u[:, i] * v[:, j] + u[:, j] * v[:, i]
    m[n:, :n] = m[:n, n:].T
    m[n:, n:] = (
        u[np.ix_(i, i)] * v[np.ix_(j, j)]
        + u[np.ix_(j, j)] * v[np.ix_(i, i)]
        + u[np.ix_(i, j)] * v[np.ix_(j, i)]
        + u[np.ix_(j, i)] * v[np.ix_(i, j)]
    )
    return m


def local(coords, z):
    """Keep the key blocks. No doubling of off-diagonal entries here."""
    return coords.fill(np.r_[z.diagonal(), z[coords.i, coords.j]])


def invert(m):
    chol = la.cholesky(m, lower=True, check_finite=False)
    gram, ok = dpotri(chol, lower=True, overwrite_c=True)
    require(ok == 0, "primal inverse")
    return np.tril(gram) + np.tril(gram, -1).T


def fraction(coords, block, db, whole, dw, resolution=4):
    """Preserve both a family of short blocks and one dense cone."""

    def test(h):
        try:
            coords.local(block + h * db)
            la.cholesky(whole + h * dw, lower=True, check_finite=False)
            return True
        except la.LinAlgError:
            return False

    if test(1.0):
        return 1.0
    lo, hi = 0.0, 1.0
    while lo == 0.0:
        q = hi / 2
        require(q > 1e-9, "tiny step")
        if test(q):
            lo = q
        else:
            hi = q
    for _ in range(resolution):
        q = (lo + hi) / 2
        if test(q):
            lo = q
        else:
            hi = q
    return lo


def path(c, r, keys, goal=0.002, verbose=False):
    n = len(keys)
    coords = Coordinates(keys)
    scale = np.sqrt(c.diagonal())
    units = np.outer(scale, scale)
    cov = c / units
    obj = local(coords, r * units)
    d = np.eye(n) * 0.2
    while True:
        try:
            la.cholesky(cov - d)
            break
        except la.LinAlgError:
            d *= 0.5
            require(d[0, 0] > 1e-6, "initial interior")
    y = obj + np.eye(n)

    def gap(d, y):
        return float(np.sum(cov * y) - np.sum(obj * d))

    history = []
    for it in range(70):
        current = gap(d, y)
        require(0 < current < 1e6, "strict duality")
        if current <= goal:
            break
        g = cov - d
        a = local(coords, y) - obj
        invg = invert(g)
        invd = coords.local(d)[1]
        hess = product_hessian(coords, invg, y) + product_hessian(coords, invd, a)
        diag = np.sqrt(hess.diagonal())
        hess /= np.outer(diag, diag)
        hess.flat[:: len(hess) + 1] += 1e-13
        fac = la.cholesky(hess)
        del hess

        def newton(centering=0.0, correction_g=0.0, correction_d=0.0):
            rhs = coords.pull(
                obj + centering * (invd - invg) + correction_d - correction_g
            )
            delta = coords.fill(la.cho_solve((fac, False), rhs / diag) / diag)
            move = (
                centering * invg
                - y
                + correction_g
                + sym(invg @ (csr_matrix(delta) @ y))
            )
            # Keep both constraints exactly in the parameterization.
            change = local(coords, move)
            h = fraction(coords, d, delta, g, -delta)
            k = fraction(coords, a, change, y, move)
            return delta, move, h, k

        dx, dy, h, k = newton()
        trial = gap(d + h * dx, y + k * dy)
        rho = min(0.5, max(0.005, (trial / current) ** 3))
        # The dense cone has primal movement -dx, the local cone +dx.
        # newton uses +correction_g on the dense slack and +correction_d
        # on the block slack. Equate the two local parts after each step.
        dx_sparse = csr_matrix(dx)
        cg = sym(invg @ (dx_sparse @ dy))
        cd = sym(invd @ (dx_sparse @ local(coords, dy))) * (-1.0)
        inc, move, u, v = newton(rho * current / (2 * n), cg, cd)
        dec = gap(d + 0.98 * u * inc, y + 0.98 * v * move)
        if dec > 0.995 * current or dec > trial * 1.5:
            inc, move, u, v = dx, dy, h, k
        d += 0.98 * u * inc
        y += 0.98 * v * move
        if verbose:
            print(
                "primal-dual",
                it + 1,
                round(current, 6),
                round(u, 6),
                round(v, 6),
                round(gap(d, y), 8),
                flush=True,
            )
        history.append(gap(d, y))
        del cg, cd, dx, dy, inc, move
    z = la.cholesky(y, lower=True) / scale[:, None]
    return d * units * (1 - 2e-7), z, history


def solve(p, c, r, rank, charge, keys, verbose=False):
    d, z, h = path(c, r, keys, verbose=verbose)
    t = audit(p, c, r, rank, charge, keys, d, z)
    if verbose:
        print("checked", t, "steps", len(h), flush=True)
    return d / 1.00001, t
