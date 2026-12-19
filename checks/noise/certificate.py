"""A joint score bound over *all* block decompositions, independent of fitted rank."""

import numpy as np
from scipy.linalg import svd
from common import require
from model import sym, infinity


def features(keys, x, w):
    # For exact low rank, a unit-vector assignment annihilating this
    # array would eliminate the whole shared contribution from the dual.
    out = np.zeros((len(np.unique(keys)), w.shape[1] * x.shape[1]))
    product = (w[:, :, None] * x[:, None, :]).reshape(len(keys), -1)
    np.add.at(out, keys, product)
    return out


def unit_rows(z):
    norms = np.linalg.norm(z, axis=1)
    bad = norms < 1e-9
    if bad.any():
        z[bad] = np.eye(len(z))[bad]
        norms[bad] = 1.0
    return z / norms[:, None]


def vectors(a, steps=8):
    """Alternate column projection and row normalization. Only the final Gram matters."""
    u, s, _ = svd(a, full_matrices=False)
    u = u[:, s > 1e-10 * s[0]]
    y = np.eye(len(a))
    costs = []
    for i in range(steps):
        y = unit_rows(y - u @ (u.T @ y))
        costs.append(float(np.linalg.norm(y.T @ a) ** 2))
    return y, costs


def mat_bound(c, keys, w, y):
    # The witness is the row normalization of the finite Y. This gives
    # an exact PSD kernel of diagonal one even with imperfect convergence.
    require(y.shape[0] == len(np.unique(keys)) and np.all(np.isfinite(y)), "witness")
    lengths = np.sqrt(np.sum(y * y, axis=1))
    require(np.max(abs(lengths - 1)) < 1e-9, "row normalization")
    z = y / lengths[:, None]
    r = z @ z.T
    require(
        np.max(abs(r.diagonal() - 1)) < 1e-10 and infinity(c) < 8.17, "arithmetic range"
    )
    v = sym(w.T @ (c @ w))
    inflated = c * r[np.ix_(keys, keys)]
    price = sym(w.T @ (inflated @ w))
    lower = v - price
    return v, price, lower


def second_price(p, keys, w, y, chunk=96):
    """Independent sum of inverse actions. Does not assemble the dual matrix."""
    from scipy.linalg import cho_solve, cholesky

    chol = cholesky(p, lower=True)
    n, d = w.shape
    out = np.zeros((d, d))
    z = y / np.sqrt(np.einsum("ij,ij->i", y, y))[:, None]
    for j in range(0, z.shape[1], chunk):
        signal = w[:, :, None] * z[keys, None, j : j + chunk]
        response = cho_solve((chol, True), signal.reshape(n, -1)).reshape(signal.shape)
        out += np.einsum("iak,ibk->ab", signal, response)
    return out


def contrast_bound(c, p, keys, w, x, steps=8):
    require(w.shape[0] == len(c) <= 2884 and w.shape[1] in (2, 3), "score count")
    v = sym(w.T @ c @ w)
    sd = np.sqrt(v.diagonal())
    normw = w / sd
    require(
        np.max(np.sum(normw**2, axis=0)) < 1137 and np.min(sd) > 0.01, "score units"
    )
    a = features(keys, x, normw)
    y, loss = vectors(a, steps)
    total, price, b = mat_bound(c, keys, normw, y)
    second = second_price(p, keys, normw, y)
    delta = float(np.max(abs(second - price)))
    require(
        delta < 1e-7 and np.max(abs(price)) < 4 and len(y) <= 2884, "dual cross-check"
    )
    # Exact rational witness for the subsequent probability comparison.
    # Round both entries and leave more than the numerical allowance on the diagonal.
    basis = np.round(b - 0.00001 * np.eye(len(b)), 7)
    col = np.round(sd, 11)
    require(
        np.min(np.linalg.eigvalsh(v - basis * np.outer(col, col))) > -1e-7,
        "dual upper range",
    )
    lo = float(np.linalg.eigvalsh(basis)[0])
    info = dict(
        sd=col.tolist(),
        total=total.tolist(),
        price=price.tolist(),
        proposal=b.tolist(),
        bound=basis.tolist(),
        min_eigen=lo,
        dimension=int(len(y)),
        iterations=steps,
        loss=loss,
        independent_error=delta,
    )
    return info, basis, col


def response(b, axis):
    """Choose covariances of a *single* standardized latent reading."""
    d = np.zeros(len(b))
    d[:2] = [axis, 1.0]
    require(
        b.shape in ((2, 2), (3, 3)) and min(np.linalg.eigvalsh(b)) > 1e-6,
        "positive common lower bound",
    )
    v = b @ d / np.sqrt(d @ b @ d)
    # Choose decimal targets strictly inside the feasible response ellipse.
    ans = np.round(0.999 * v, 7)
    require(feasible(b, ans), "alignment slack")
    return ans


def feasible(b, vec):
    # Test the decimal inequality by exact Schur complements.
    from fractions import Fraction as F

    def rat(t):
        return F(str(t))

    if not np.array_equal(b, b.T) or b.shape != (len(vec), len(vec)):
        return False
    x = np.array(list(map(rat, vec)), object)
    g = np.array([list(map(rat, row)) for row in b], object) - np.outer(x, x)
    while len(g):
        if g[0, 0] <= 0:
            return False
        g = g[1:, 1:] - np.outer(g[1:, 0], g[0, 1:]) / g[0, 0]
    return True


def joint_check(c, d, w, strength, cross, seed=618):
    """Construct active and inactive latent readings on the same full law.

    Only for a strictly positive full-rank shared completion.
    """
    from scipy.linalg import cholesky, solve_triangular

    g = c - d
    x = cholesky(g, lower=True)
    a = w.T @ x
    q = a.T @ np.linalg.solve(a @ a.T, cross)
    require(float(q @ q) < 1, "response infeasible")
    rng = np.random.default_rng(seed)
    null = rng.normal(size=len(c))
    null -= a.T @ np.linalg.solve(a @ a.T, a @ null)
    null /= np.linalg.norm(null)
    direction = q + np.sqrt(1 - q @ q) * null
    observed = np.sqrt(strength) * x @ direction
    augmented = np.block([[c, observed[:, None]], [observed[None, :], np.ones((1, 1))]])
    z = cholesky(augmented, lower=True)
    err = max(
        abs(direction @ direction - 1),
        float(np.max(abs(a @ direction - cross))),
        float(np.max(abs(a @ null))),
    )
    conditional = w.T @ (c - np.outer(observed, observed)) @ w
    before = w.T @ c @ w
    err = max(
        err,
        float(np.max(abs(conditional - before + strength * np.outer(cross, cross)))),
    )
    # A separate row rotation: put the reading first and factor its Schur complement.
    h = cholesky(np.roll(augmented, (1, 1), (0, 1)), lower=True)
    err = max(
        err, float(np.max(abs((w.T @ h[1:, 1:]) @ (w.T @ h[1:, 1:]).T - conditional)))
    )
    # Cross-check the scalar innovation variance in the opposite order.
    t = solve_triangular(z[:-1, :-1], observed, lower=True)
    err = max(err, abs(float(z[-1, -1] ** 2 + t @ t - 1)))
    require(err < 1e-7, "augmented verification")
    return dict(error=float(err), innovation=float(z[-1, -1] ** 2))
