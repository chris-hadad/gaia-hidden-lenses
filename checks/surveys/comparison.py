"""Gaussian observations with unknown group offsets. No saved offset or membership vectors."""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize, lsq_linear
from algebra import Residual, basis, marginal, covariance, repeat_blocks, certify_means
from common import require
from profiles import B, DENSITY, Curve
from reference import bao
from trial import grid


@dataclass(frozen=True)
class Case:
    sample: str = "all"
    offsets: str = "survey"
    law: str = "matter"
    metric: str = "release"
    floor: float = 0.288
    tau: float = 0.00225
    radius: float = 0.0
    price: float = 0.0
    rho: float = 0.0


def cross_vector(z, c):
    i = z <= 0.1
    j = (z > 0.35) & (z <= 0.70)
    v = i / i.sum() - j / j.sum()
    return v / np.sqrt(v @ c @ v)


def observation(p, c, z, g, ids, mode):
    """Return marginal precision, offset columns, signal indices, independent information."""
    x = basis(g)
    keep = np.arange(len(c))
    if mode in ("means", "innovations", "complete"):
        f, _, _, v, h, _, _, _, _, cond, t, info = repeat_blocks(c, x, ids)
        certify_means(p, ids, x, h, t)
        if mode == "means":
            return covariance(v), h, f, None
        return covariance(cond), t, f, info if mode == "complete" else None
    if mode == "common":
        x = np.ones((len(c), 1))
    elif mode == "step":
        x = basis(z <= 0.10)
    elif mode == "both":
        x = basis(g, z <= 0.10)
    elif mode == "diagonal":
        p = np.diag(1 / c.diagonal())
    elif mode == "survey":
        pass
    else:
        raise ValueError("observation")
    return p, x, keep, None


class Experiment:
    def __init__(self, p, c, z, g, ids, case):
        self.spec = case
        self.z = z
        w, x, keep, j = observation(p, c, z, g, ids, case.offsets)
        self.w = w
        self.x = x
        self.keep = keep
        self.info = j
        self.prec = np.linalg.inv(np.array(bao.covariance(case.metric, True), float))
        self.den = (
            np.linalg.inv(DENSITY)
            if case.law == "shared"
            else np.diag([float(case.law == "matter") / case.tau**2, 0])
        )
        self.curve = Curve(z[keep], grid())
        self.metric = Residual(w, x, j)
        self.wgt = None
        if case.radius or case.price:
            require(
                case.offsets == "survey"
                and not case.rho
                and not (case.radius and case.price),
                "choice",
            )
            u = self.metric.px.sum(axis=1)
            self.wgt = u / u.sum()
            self.center = x - np.outer(np.ones(len(x)), self.wgt @ x)
            self.wx = w @ self.center
            self.small = self.center.T @ self.wx
        if case.rho:
            require(case.offsets == "survey" and case.sample == "all", "cross")
            self.v = cross_vector(z, c)
            self.mx = x.T @ self.v
            self.zscale = self.prec[0, 0] ** 0.5
            self.cross = np.linalg.inv(
                x.T @ self.metric.px
                + case.rho**2 / (1 - case.rho**2) * np.outer(self.mx, self.mx)
            )

    def nuisance(self, y, d):
        """Return whitened dual vectors, allowed group difference, extra cost and range."""
        r = self.spec.rho
        a = self.prec @ y
        cost = 0.0
        if self.wgt is not None:
            b = bounded_solution(
                self.small, self.wx.T @ d, self.spec.radius, self.spec.price
            )
            b = b - self.wgt @ (d + self.x @ b)
            s = self.w @ (d + self.x @ b)
            if self.spec.price:
                cost = (np.ptp(b) / self.spec.price) ** 2
        elif r:
            R = 1 - r**2
            t = d @ self.v
            volume = y[0] * self.zscale
            b = -self.cross @ (
                self.metric.px.T @ d + self.mx * (r * r * t - r * volume) / R
            )
            u = d + self.x @ b
            f = u @ self.v
            s = self.w @ u + self.v * r * (r * f - volume) / R
            a[0] += self.zscale * r * (r * volume - f) / R
        else:
            s, b = self.metric.apply(d)
            if self.info is not None:
                cost = b @ self.info @ b
        return a, s, b, cost

    def evaluate(self, q, m, b, full=False):
        shared = self.spec.law == "shared"
        scale = (m / 0.30) ** 0.23 * (b / B) ** 0.13 if shared else 1.0
        y, d, back = self.curve.evaluate(q, m, scale)
        a, s, move, cost = self.nuisance(y, d)
        extra = np.array([m - 0.30, b - B])
        w = self.den @ extra
        if full:
            # Retain the signal direction and joint-noise image only in memory.
            return np.r_[y, d + self.x @ move, extra], np.r_[a, s, w], move, back, cost
        energy = y @ a + (d + self.x @ move) @ s + extra @ w + cost
        g, gm, gr = back(a, s)
        grad = w + np.array([gm, 0.0])
        if shared:
            grad += np.array([0.23 / m, 0.13 / b]) * gr
        return energy, g, grad


def bounded_solution(h, g, e, tau):
    # Minimize a centered quadratic plus a range penalty. Use active-set box least squares.
    n = len(g)
    require((tau > 0) != (e > 0), "one shift law")
    # Instead of adding a ridge, factor the centered metric on its non-null subspace.
    val, v = np.linalg.eigh((h + h.T) / 2)
    require(
        abs(val[0]) < 1e-6 and val[1] > 0.0001 and abs(g.sum()) < 1e-6, "common null"
    )
    q = v[:, 1:] * np.sqrt(val[1:])
    f = -(g @ v[:, 1:]) / np.sqrt(val[1:])
    if e:
        b = lsq_linear(
            q.T, f, bounds=(-2 * e, 2 * e), method="bvls", tol=1e-13, max_iter=100
        )
        require(b.success and np.max(abs(b.x)) <= 2 * e + 1e-14, "signed solution")
        return np.clip(b.x, -2 * e, 2 * e)

    # The quadratic has Hessian h. The extra observation costs range squared / tau squared.
    def objective(d):
        a = d[:-1]
        return 0.5 * a @ h @ a + g @ a + 0.5 * (2 * d[-1] / tau) ** 2, np.r_[
            h @ a + g, 4 * d[-1] / tau**2
        ]

    mat = np.block([[np.eye(n), np.ones((n, 1))], [-np.eye(n), np.ones((n, 1))]])

    # Scale the objective and variables independently for a stable small QP.
    def scaled(x):
        f, a = objective(x * 0.01)
        return f, a * 0.01

    out = minimize(
        scaled,
        np.zeros(n + 1),
        jac=True,
        method="SLSQP",
        constraints=dict(type="ineq", fun=lambda x: mat @ x, jac=lambda x: mat),
        options={"maxiter": 100, "ftol": 1e-12},
    )
    require(np.all(np.isfinite(out.x)) and np.min(mat @ out.x) > -1e-6, "price QP")
    return out.x[:-1] * 0.01


def dataset(raw, mask):
    ids, g, z, _, p, c = raw
    return (
        marginal(p, mask),
        c[np.ix_(mask, mask)],
        np.array(z, float)[mask],
        g[mask],
        ids[mask],
    )


def inputs():
    from loading import load

    ids, g, z, h, p = load()
    return ids, g, z, h, p, covariance(p)


def values(row):
    return np.array(row["levels"]), row["m"], row["b"]


def legitimate(original, spec):
    for sign in ("up", "down"):
        q, m, b = values(original[sign])
        require(
            min(q) > 0
            and max(q) < 5
            and np.all((1 if sign == "up" else -1) * np.diff(q) >= 0)
            and spec.floor <= m <= 0.31
            and 0.020 <= b <= 0.025
            and (b == B or spec.law == "shared"),
            "density or matter range",
        )
