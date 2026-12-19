"""Descriptive price on a proposed response, with no attribution from a fitted column."""

import math
import numpy as np
from scipy.linalg import cholesky, solve_triangular

from common import require
from comparison import SCOPES


def derivative(z, h):
    """Derivative and finite positive step at the synthetic target, in magnitudes."""
    from numpy.polynomial.legendre import leggauss

    t, w = leggauss(16)

    def at(a):
        return (
            a**3 * (0.30 + 0.00009 * a)
            + 0.69991 * a ** (-2.7) * np.exp(3.6 * (1 - 1 / a))
        ) ** (-0.5)

    def path(u):
        count = 100
        # Each row integrates the same analytic function at a different endpoint.
        res = np.zeros_like(u)
        for i in range(count):
            xx = 1 + u[:, None] / count * (i + (1 + t) / 2)
            res += at(xx) @ w
        return u * (0.5 / count) * res

    k = 5 / math.log(10.0)
    dz = 0.0001
    first = path(z)
    rate = at(1 + z) / first
    delta = np.log(path(z + dz) / first)
    return (
        k
        * np.column_stack(
            [
                rate * dz,
                (rate + 1 / (1 + h)) * dz,
                delta,
                delta + np.log1p(dz / (1 + h)),
            ]
        )
        / np.sqrt(6)
    )


def second(z, h, mod):
    """Independent target integrals in scale factor, preserving each frame."""
    late = mod["independent"].Late(np.r_[z, z + 0.0001])
    n = len(z)
    i = late.turn[:n]
    x = 1 / (1 + z)
    rate = (
        (0.00009 + 0.30 * x + 0.69991 * x**6.7 * np.exp(3.6 * (1 - x))) ** (-0.5)
        * x
        * x
    )
    a = rate * 0.0001 / i
    b = late.turn[n:] / i
    return (
        5
        * np.array(
            [
                a / np.log(10),
                (a + 0.0001 / (1 + h)) / np.log(10),
                np.log10(b),
                np.log10(b * (1 + 0.0001 / (1 + h))),
            ]
        ).T
    ) / np.sqrt(6)


def run(data, c, mod, actual, matched):
    _, g, z, h, p = data
    z, h = np.array(z, float), np.array(h, float)
    # This optional test requires the stated low-redshift and upper-end support.
    require(
        min(z) > 0.0005 and max(z) + 0.0001 < 2.4 and min(h) > 0, "derivative support"
    )
    y = derivative(z, h)
    disagreement = float(np.max(abs(y - second(z, h, mod))))
    require(disagreement < 1e-10, "independent shift")
    y2 = np.linalg.solve(cholesky(c, lower=True), y)
    factor = cholesky(c, lower=True)
    completed = c @ matched
    check = solve_triangular(factor, completed, lower=True)
    k = y.T @ matched
    ratios = np.sum(y * (p @ y), axis=0)
    err = max(
        float(abs(k - y2.T @ check).max()),
        float(abs(ratios - (y2 * y2).sum(axis=0)).max()),
    )
    groups = np.eye(max(g) + 1)[g]
    null = float(abs(groups.T @ matched).max())
    require(err < 1e-8 and null < 1e-7, "profiled response")
    out = dict(
        shift_disagreement=disagreement,
        consistency=err,
        offset_orthogonality=null,
        tests={},
    )
    for j, model in enumerate(("linear_hd", "linear_both", "step_hd", "step_both")):
        ratio = ratios[j]
        require(ratio > 0, "amplitude")
        effects = {}
        for i, name in enumerate(SCOPES):
            b = k[j, 2 * i : 2 * i + 2]
            limit = 0.25 if i == 0 else 0.15
            safe = limit**2 / (float(b @ b) + limit**2 * (ratio + 0.0001) + 0.0001)
            info = dict(cross_norm=float(np.linalg.norm(b)), safe_fraction=float(safe))
            if ratio < 0.999:
                a = actual[name]
                r = b / np.sqrt(1 - ratio)
                info.update(effective=float(np.linalg.norm(r)))
                # Report a direct augmented ceiling only for a modest correction.
                if info["effective"] < 1 and ratio < 0.95:
                    G = np.array(a["gram"]) + np.outer(r, r)
                    info["bound"] = mod["likelihood"].certified(
                        G, a["ceiling"]["weights"], pad=0.0003
                    )
            effects[name] = info
        out["tests"][model] = dict(norm_squared=float(ratio), limits=effects)
    return out
