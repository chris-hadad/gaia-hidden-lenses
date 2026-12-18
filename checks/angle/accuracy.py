"""Checks on operations controlling the numerical margins. No evaluation on observations."""

from fractions import Fraction
import numpy as np
from scipy.linalg import cho_solve, cholesky
from common import require
from independent import Late, integral
from early import RADIATION, UNIT, L, STAR, DRAG, TARGET_B
from horizons import GAMMA
from rising import tail
from scale import surfaces
from rules import standardize
from profiles import K
from trial import grid


def moment(n):
    x, w = np.polynomial.legendre.leggauss(n)
    require(min(w) > 0 and max(abs(x)) < 1, "weights")
    value = max(
        abs(
            sum(Fraction(v) * Fraction(t) ** j / 2 for t, v in zip(x, w, strict=True))
            - Fraction((j + 1) % 2, j + 1)
        )
        for j in range(2 * n)
    )
    require(value < Fraction(1, 10**14), "moments")
    return float(value)


def closed(m, b, epoch):
    # Integral in scale factor at zero residual, evaluated by its antiderivative.
    k = 0.75 * b / GAMMA
    a = 1 / epoch
    x, y = RADIATION / m, 1 / k
    return (
        2
        * UNIT
        / np.sqrt(3 * m * k)
        * np.log((np.sqrt(a + x) + np.sqrt(a + y)) / (np.sqrt(x) + np.sqrt(y)))
    )


def scale_check():
    out = {}
    for law in ("scaled", "integrated"):
        m, b, f, u = surfaces(law)
        q = m[:, None]
        r = b[None, :]
        if law == "integrated":
            rd = closed(q, r, DRAG)
            rs = closed(q, r, STAR)
        else:
            rd = 147 * np.exp(-0.23 * np.log(q / 0.30) - 0.13 * np.log(r / TARGET_B))
            rs = rd / 1.02
        error = np.max(abs(f - np.sqrt(0.31 / q) * 147 / rd))
        second = np.max(abs(u - 100 * rs / rd))
        require(error < 1e-12 and second < 1.0e-11, "horizon tensor")
        out[law] = dict(
            cells=(len(m) - 1) * (len(b) - 1),
            nodes=f.size,
            f=[f.min(), f.max()],
            eta=[u.min(), u.max()],
            scale_error=error,
            ratio_error=second,
        )
    return out


def tail_check():
    errors = []
    for status in ("local", "global"):
        for mu in (0.28, 0.294, 0.31):
            high, fixed, der = tail(mu, status)

            def g(m, u):
                x = 3.33
                q = u * m / 0.31 + (m / 0.31 - 1) * RADIATION * x**4
                if status == "global":
                    y = integral(x, STAR, m, q)
                else:
                    y = integral(x, L, m, q) + integral(L, STAR, m, 0.0)
                return K * np.sqrt(m / 0.31) * y

            for level in (0.0, 0.41, 0.79, 1.0, 5.0):
                at = high(level)[0] + fixed
                errors.append(abs(at - g(mu, level)))
                delta = 1e-6
                gradient = (g(mu + delta, level) - g(mu - delta, level)) / (2 * delta)
                require(der[0] - 1.0e-6 < gradient < der[1] + 1.0e-6, "tail derivative")
                for m in (0.28, 0.287, 0.30, 0.31):
                    require(g(m, level) < at + max((m - mu) * der) + 1.0e-9, "tangent")
    require(max(errors) < 1e-10, "tail representation")
    return dict(atoms=len(errors), maximum=max(errors))


def constants(workspace):
    sky, c, (curve, u, a, d) = workspace
    late = Late(sky.z)
    errors = []
    for j in (0, 100, 188, 190, 333, 543, len(u) - 1):
        y, s, p = late.integrate(0.28, np.full(len(grid()) + 15, u[j]))
        errors.extend(
            [np.max(abs(a[j] - K * y)), np.max(abs(d[j] - 5 * np.log10(s / late.turn)))]
        )
    require(max(errors) < 1e-10, "fixed levels")
    return dict(
        constant_error=max(errors),
        surfaces=scale_check(),
        tail=tail_check(),
        moment={str(k): moment(k) for k in [12, 16, 18]},
    )


def check_scores(workspace, case, args, terms):
    sky, c, tab = workspace
    a, z, h, early, gw, *extra = terms
    # Integer label cancellations are checked at construction. Recheck here and
    # evaluate the full covariance of the relevant linear forms with separate solves.
    v = np.stack([z[0], z[4], early, *extra], axis=1)
    require(
        np.max(abs(sky.x.T @ v)) < 1e-8 and np.linalg.matrix_rank(v) == v.shape[1],
        "scores",
    )
    factor = cholesky(sky.p, lower=True)
    solved = cho_solve((factor, True), v)
    error = np.linalg.norm(sky.p @ solved - v, axis=0) + np.linalg.norm(
        1e-12 * (abs(sky.p) @ abs(solved)), axis=0
    )
    diff = np.max(abs(v.T @ (c @ v - solved)))
    require(max(error) < 1e-7 and diff < 1e-8, "score solves")
    cov_a = np.linalg.inv(sky.prec[case["metric"]])
    ca = np.linalg.cholesky(cov_a)
    ch = np.linalg.cholesky(sky.full)
    w = np.zeros((5, len(sky.z)))
    w[[0, 4]] = solved[:, :2].T
    vals = (a @ ca) @ (a @ ca).T + z @ w.T + (h @ ch) @ (h @ ch).T
    err = float(abs(vals - args[0]).max())
    eigen = np.linalg.eigvalsh(standardize(vals))
    require(err < 1e-8 and min(eigen) > 0.2 and max(eigen) < 2.2, "score covariance")
    if case["scope"] == "none":
        require(not h[:, 2].any(), "angle leakage")
    return dict(
        rank=int(v.shape[1]),
        score_error=max(error),
        variance_error=diff,
        covariance_error=err,
        eigen_floor=min(eigen),
        weight_sums=np.sum(abs(v), axis=0).tolist(),
    )
