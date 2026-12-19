"""Check the two witnesses directly in precision space and certify the small blocks."""

from fractions import Fraction
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from common import require


def positive(a):
    """Rational Schur pivots on a small binary symmetric matrix."""
    require(a.shape[0] == a.shape[1] <= 4 and np.array_equal(a, a.T), "short block")
    b = np.array([[Fraction(float(t)) for t in row] for row in a], object)
    while len(b):
        if b[0, 0] <= 0:
            return False
        b = b[1:, 1:] - np.outer(b[1:, 0], b[0, 1:]) / b[0, 0]
    return True


def check(p, c, v, keys, d, z):
    # Work from a newly constructed ordering, without the optimizer's layout.
    n = len(keys)
    require(
        n <= 2884
        and p.shape == c.shape == z.shape == d.shape == (n, n)
        and np.array_equal(p, p.T)
        and np.isfinite(z).all()
        and np.isfinite(v).all()
        and np.array_equal(d, d.T)
        and abs(v @ c @ v - 1) < 1e-7
        and np.linalg.norm(v) < 34,
        "dimensions",
    )
    order = np.argsort(keys, kind="stable")
    pieces = np.split(order, np.flatnonzero(np.diff(keys[order])) + 1)
    unused = np.count_nonzero(d)
    correction = 0.0
    for i in pieces:
        base = d[np.ix_(i, i)]
        unused -= np.count_nonzero(base)
        require(positive(base), "block sign")
        q = v[i]
        u = z[i]
        gram = u @ u.T
        candidate = 0.5 * (gram + gram.T) - np.outer(q, q)
        scale = float(np.trace(gram) + q @ q)
        # Leave a positive buffer exceeding the bounds for the short Gram
        # evaluation, the outer product and conversion of the contrast units.
        backup = max(0.0, -float(np.linalg.eigvalsh(candidate)[0]))
        require(
            positive(candidate + (backup + 5e-11 * (scale + 1e-12)) * np.eye(len(i))),
            "dual sign",
        )
        addition = backup + 1.0e-10 * (scale + 1e-12)
        correction += float(addition * sum(c.diagonal()[i]))
    require(unused == 0 and np.sum(z * z) < 1150, "block support")
    chol = np.linalg.cholesky(p)

    def row(a):
        return float(np.max(np.sum(abs(a), axis=1)))

    defect = row(p - chol @ chol.T) + 2e-12 * row(chol) * row(chol.T)
    require(defect < 4e-8 and row(d) < 6 and row(c) < 8.17, "precision factor")
    # If D^(1/2) P D^(1/2) is dominated by scale * I,
    # D/scale is a feasible local covariance. No inverse in this check.
    mat = chol.T @ (d @ chol)
    shifted = 1.000001 * np.eye(n) - 0.5 * (mat + mat.T)
    w = cholesky(shifted, lower=True)
    product = float(np.max(abs(chol).T @ (abs(d) @ abs(chol).sum(axis=1))))
    margin = (
        row(shifted - w @ w.T)
        + 6.0e-12 * (product + 1 + row(w) * row(w.T))
        + defect * row(d)
    )
    require(margin < 2.99e-6, "independent positive law")
    # <C,ZZ'> is the energy of a precision triangular solve.
    x = solve_triangular(chol, z, lower=True)
    res = np.linalg.norm(z - chol @ x) + 2.0e-12 * np.linalg.norm(
        chol
    ) * np.linalg.norm(x)
    energy = float(np.sum(np.sum(x * x, axis=1)))
    require(res < 2.0e-8 and energy < 1.5, "precision solve")
    lower = 1 - (energy + correction + 1.5e-6) / 0.999999
    upper = 1 - (float(v @ d @ v) - 1e-7) / (1.000004 * 1.000001)
    require(lower <= upper, "primal and dual order")
    return dict(
        lower=lower,
        upper=upper,
        scale=1.000004,
        gram_error=margin,
        defect=defect,
        residual=float(res),
        cost=energy,
        correction=correction,
        checked_blocks=len(pieces),
    )
