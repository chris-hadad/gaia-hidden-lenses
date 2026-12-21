"""Additional direct fits retaining the projected direction of the discrepancy."""

from math import sqrt
import numpy as np
from .common import require
from .cells import Scores, vec, plain, scalar, index, gls

DIMS = dict(profile=1200, profile4=1200, smooth=984)


class Profile(Scores):
    def __init__(self, pair):
        super().__init__(pair)
        # Two anomaly components for regime selection. Use H to estimate the motion.
        self.fitters = []
        self.logweight = []
        contrast = np.column_stack([-pair.axes[2:], np.eye(4)])
        for sig, prob in ((0.0, 0.8), (0.09, 0.06), (0.22, 0.075), (0.425, 0.065)):
            base = pair.velocity_cov.copy()
            for P in (40, 60, 80):
                b = pair.motion @ pair.orbit(P)
                base += b @ b.T * sig**2 / 9.0
            s = contrast @ base @ contrast.T
            L = np.linalg.cholesky(s)
            self.fitters.append((gls(pair.axes, base), np.linalg.solve(L, contrast)))
            self.logweight.append(np.log(prob) - np.log(np.diag(L)).sum())

    def summarize(self, r):
        _, _, axis, scale, old, recent, chord = self.variables(r)
        clean = abs(recent) * scale <= 1.5
        g = np.where(clean, recent, 0.0 + 0.0j)
        y = np.column_stack(
            [chord.real, chord.imag, g.real, g.imag, old.real, old.imag]
        )
        # The quality class is a function of the recent discrepancy alone.
        drift = g - chord
        norm = abs(drift)
        q = np.sum((y[:, :4] @ self.partial.scale.T) ** 2, axis=1)
        out = {}
        for name, model in (("profile", self.active), ("profile4", self.partial)):
            inputs = y[:, : model.dim]
            v0 = vec(inputs @ model.baseline.T)
            v1 = vec(inputs @ model.robust.T)
            small = plain(v0, axis, scale)
            along = scalar(v1, drift)
            z = abs(v1) * norm
            bearing = (np.abs(along) > 0.75 * z).astype(np.int64) + (
                np.abs(along) > 0.92 * z
            )
            bearing += 3 * (along > 0)
            orientation = (np.abs(scalar(v1, axis)) > 0.75 * abs(v1)).astype(np.int64)
            level = (q > 20.0).astype(np.int64) + (q > 65.0) + (q > 170.0)
            # 4 groups x 18 speeds x 12 directions.
            high = (
                192
                + 216 * level
                + 12 * index(abs(v1) * scale, 18, 0.10)
                + 2 * bearing
                + orientation
            )
            # The last group is deliberately coarser.
            retained = (
                chord if model.dim == 4 else vec(y[:, [0, 1, 4, 5]] @ self.rejected.T)
            )
            weak = (np.abs(scalar(retained, axis)) > 0.50 * abs(retained)).astype(
                np.int64
            ) + (np.abs(scalar(retained, axis)) > 0.87 * abs(retained))
            lost = 1056 + 3 * index(abs(retained) * scale, 48, 0.04) + weak
            out[name] = np.where(clean, np.where(q < 4.6, small, high), lost)
        # An approximate mixture of four amplitude scales. The decision risk
        # uses actual physical alternatives with no Gaussian orbit approximation.
        solution = []
        logw = []
        for (A, B), const in zip(self.fitters, self.logweight):
            solution.append(vec(y @ A.T))
            wt = y @ B.T
            logw.append(const - 0.5 * np.einsum("ij,ij->i", wt, wt))
        logs = np.array(logw)
        prior = np.exp(logs - logs.max(axis=0))
        prior /= prior.sum(axis=0)
        v = np.sum(prior * np.array(solution), axis=0)
        fluc = 1 - prior[0]
        h = np.sum(prior * np.array([0.0, 0.09, 0.22, 0.425])[:, None], axis=0)
        b = abs(v)
        x = plain(v, axis, scale)
        sector = (h > 0.16).astype(np.int64) + (h > 0.28)
        align = (abs(scalar(drift, v)) > 0.6 * norm * b).astype(np.int64) + (
            abs(scalar(drift, v)) > 0.90 * norm * b
        )
        strong = (
            192
            + 216 * sector
            + 9 * index(scale * b, 24, 0.08)
            + 3 * align
            + (
                (abs(scalar(v, axis)) > 0.52 * b).astype(np.int64)
                + (abs(scalar(v, axis)) > 0.86 * b)
            )
        )
        time = vec(y[:, [0, 1, 4, 5]] @ self.rejected.T)
        lost = (
            840
            + 3 * index(abs(time) * scale, 48, 0.04)
            + (abs(scalar(time, axis)) > 0.5 * abs(time)).astype(np.int64)
            + (abs(scalar(time, axis)) > sqrt(0.75) * abs(time))
        )
        out["smooth"] = np.where(clean, np.where(fluc < 0.20, x, strong), lost)
        for k, labels in out.items():
            require(np.min(labels) >= 0 and np.max(labels) < DIMS[k], "cell count")
        return out
