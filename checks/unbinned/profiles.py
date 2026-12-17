"""Independent of survey means. Piecewise constant q, with radial heights at acoustic nodes."""

from dataclasses import dataclass
from functools import lru_cache
import math
import numpy as np
from scipy.special import ndtr, ndtri

from common import require
from reference import bao, a
from experiment3 import coupling, compressed, decimals

BAO = np.array([0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.33])
K = float(a.K)
MAG = 5 / math.log(10)
CUT = ndtri(0.95)
NEED = CUT + ndtri(0.8)
B = 0.02244
DENSITY = np.array([[1221.7 / 0.49**2, -42.219 / 0.49], [-42.219 / 0.49, 9.896]]) * 1e-9


def turn(x):
    return 0.69991 * x ** (-2.7) * np.exp(3.6 * (1 - 1 / x))


@lru_cache(maxsize=5)
def quadrature(order):
    return np.polynomial.legendre.leggauss(order)


class Curve:
    """A low-dimensional ordered staircase still predicts every observed row."""

    def __init__(self, z, extra=(), order=8):
        self.z = np.array(z, float)
        grid = np.unique(np.r_[self.z, BAO, extra, np.arange(1, 96) / 40, 2.4])
        require(grid.min() > 0 and grid.max() <= 2.4, "grid")
        self.points = grid
        self.i = np.searchsorted(grid, self.z)
        self.j = np.searchsorted(grid, BAO)
        # Each change point has distinct left and right levels. Acoustic nodes also carry point levels.
        self.nodes = np.unique(np.r_[BAO, extra, 2.4])
        self.pos = np.searchsorted(self.nodes, grid) + np.searchsorted(BAO, grid)
        self.rad = self.pos[self.j] + 1
        self.n = len(self.nodes) + len(BAO)
        self.centers = np.zeros(self.n)
        self.centers[self.rad] = BAO
        self.centers[np.setdiff1d(np.arange(self.n), self.rad)] = (
            np.r_[0, self.nodes[:-1]] + self.nodes
        ) / 2
        left = np.r_[0, grid[:-1]]
        t, w = quadrature(order)
        x = 1 + left[:, None] + np.diff(np.r_[0, grid])[:, None] * (1 + t) / 2
        self.w = np.diff(np.r_[0, grid])[:, None] * w / 2
        self.cube = x**3
        self.r = 0.00009 * x**4
        self.t = np.cumsum(
            np.sum(self.w / np.sqrt(0.30 * self.cube + self.r + turn(x)), axis=1)
        )
        self.h = 1 / np.sqrt(
            0.30 * (1 + BAO) ** 3 + 0.00009 * (1 + BAO) ** 4 + turn(1 + BAO)
        )
        self.T = self.acoustic(self.t[self.j], self.h)

    def acoustic(self, u, h):
        return (
            K
            * np.r_[
                np.cbrt(0.295 * h[0] * u[0] ** 2),
                np.column_stack([u[1:], h[1:]]).ravel(),
            ]
        )

    def evaluate(self, levels, m, ratio=1.0):
        require(len(levels) == self.n and min(levels) > 0, "density")
        h = 1 / np.sqrt(m * self.cube + self.r + levels[self.pos, None])
        integ = np.cumsum((self.w * h).sum(axis=1))
        heights = 1 / np.sqrt(
            m * (1 + BAO) ** 3 + 0.00009 * (1 + BAO) ** 4 + levels[self.rad]
        )
        ac = ratio * self.acoustic(integ[self.j], heights)
        sn = MAG * np.log(integ[self.i] / self.t[self.i])

        def reverse(wb, ws):
            # Adjoint of the two cumulative sums and point heights.
            left = np.r_[
                2 * wb[0] * ac[0] / (3 * integ[self.j[0]]), ratio * K * wb[1::2]
            ]
            right = np.r_[wb[0] * ac[0] / (3 * heights[0]), ratio * K * wb[2::2]]
            delta = np.bincount(self.i, MAG * ws / integ[self.i], minlength=len(integ))
            delta[self.j] += left
            scale = -0.5 * np.cumsum(delta[::-1])[::-1, None] * self.w * h**3
            g = np.bincount(self.pos, scale.sum(axis=1), minlength=self.n)
            g[self.rad] += -0.5 * right * heights**3
            gm = (scale * self.cube).sum() - 0.5 * (right * heights**3) @ (
                (1 + BAO) ** 3
            )
            return g, gm, ac @ wb

        return ac - self.T, sn, reverse


@dataclass(frozen=True)
class Case:
    calibration: str = "matter"
    floor: float = 0.28
    step: float = 0.0
    random: float = 0.0
    rho: float = 0.0
    metric: str = "release"
    gain: float = 1.0
    anchor: float = 0.0
    tau: float = 0.00225


class Law:
    def __init__(self, p, z, form="full", c=None):
        self.z = decimals(z)
        self.form = form
        self.step = np.array([float(v <= a.D(".10")) for v in self.z])
        self.norm = None
        if form == "full":
            self.apply = lambda y: p @ y
        else:
            w = compressed(p, self.z)
            if form == "plus":
                tail = p @ self.step - w.T @ (w @ self.step)
                require(self.step @ tail > 1e-8, "unsupported increment")
                w = np.vstack([w, tail / np.sqrt(self.step @ tail)])
            else:
                require(form == "spline", "form")
            self.apply = lambda y: w.T @ (w @ y)
        self.e = self.apply(np.ones(len(z)))
        self.m = self.e.sum()
        self.f = self.apply(self.step) - self.e * (self.step @ self.e / self.m)
        self.info = self.step @ self.f
        if c is not None:
            v = coupling(z)
            self.norm = v / np.sqrt(v @ c @ v)

    def weigh(self, case):
        wb = np.linalg.inv(np.array(bao.covariance(case.metric, True), float))
        r = case.rho
        require(not r or self.form == "full" and self.norm is not None, "cross law")
        require(
            not (case.step and case.random or r and (case.step or case.random)),
            "one stress",
        )
        require(not (case.step or case.random) or self.info > 1e-9, "step")

        def operation(ac, d):
            offset = -(self.e @ d) / self.m
            u = self.apply(d) + offset * self.e
            move = 0.0
            if case.step or case.random:
                denom = self.info + (1 / case.random**2 if case.random else 0)
                move = -self.f @ d / denom
                if case.step:
                    move = np.clip(move, -2 * case.step, 2 * case.step)
                offset -= move * (self.e @ self.step) / self.m
                u += move * self.f
            w = wb @ ac
            if r:
                b = ac[0] * np.sqrt(wb[0, 0])
                t = self.norm @ d
                w[0] += np.sqrt(wb[0, 0]) * r * (r * b - t) / (1 - r * r)
                u += self.norm * r * (r * t - b) / (1 - r * r)
            delta = move if case.step else 0.0
            return w * case.gain**2, u * case.gain**2, offset, delta

        return operation


def values(row):
    return np.array(row["levels"]), row["m"], row["b"]


def comparisons(t, us):
    out = []
    for u in us:
        ac, sn, _ = t.evaluate(np.full(t.n, u), 0.28)
        out.append((ac + t.T, sn))
    return tuple(np.array(x) for x in zip(*out))


def objective(law, case, curve):
    operator = law.weigh(case)
    shared = case.calibration == "shared"
    prec = (
        np.linalg.inv(DENSITY)
        if shared
        else np.diag([float(case.calibration == "matter") / case.tau**2, 0.0])
    )

    def evaluate(q, m, b):
        ratio = (m / 0.3) ** 0.23 * (b / B) ** 0.13 if shared else 1.0
        y, sn, reverse = curve.evaluate(q, m, ratio)
        w, u, off, delta = operator(y, sn)
        den = np.array([m - 0.30, b - B])
        wd = prec @ den
        score = wd @ den
        energy = w @ y + u @ (sn + delta * law.step) + score
        g, gm, gr = reverse(w, u)
        grad = wd + np.array([gm, 0.0])
        if shared:
            grad += np.array([0.23 / m, 0.13 / b]) * gr
        return (
            energy,
            g,
            grad,
            dict(
                distance=float(np.sqrt(energy)),
                offset=float(off),
                delta=float(delta),
                calibration2=float(score),
                power=float(ndtr(np.sqrt(energy) - CUT)),
            ),
        )

    return evaluate
