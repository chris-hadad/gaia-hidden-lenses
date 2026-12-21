"""View functions on the actual packets. Sizes exclude the one absence cell."""

import numpy as np
from .common import require
from .response import V, U, D

SIZES = dict(old=32, new=193, chord=192, across=33, without=440, fit=504, uncut=408)


def vec(a):
    return a[:, 0] + 1j * a[:, 1]


def scalar(a, b):
    return a.real * b.real + a.imag * b.imag


def index(x, n, step):
    return np.minimum((x / step).astype(np.int64), n - 1)


def angle(y, axis, mag):
    c = np.abs(scalar(y, axis))
    return sum((c > m * mag).astype(np.int64) for m in (0.20, 0.50, 0.75, 0.90, 0.975))


def plain(y, axis, scale):
    mag = np.abs(y)
    return 6 * index(mag * scale, 32, 0.05) + angle(y, axis, mag)


def gls(A, C):
    P = np.linalg.solve(C, A).T
    b = np.linalg.solve(P @ A, P)
    require(np.max(abs(b @ A - np.eye(2))) < 1.0e-10, "unit clock")
    return b


class Fit:
    """Fit constant motion and profile the residual under two working covariances."""

    def __init__(self, pair, dim):
        A = pair.axes[:dim]
        base = pair.velocity_cov[:dim, :dim]
        models = [pair.motion[:dim] @ pair.orbit(period) for period in D["period_yr"]]
        full = base + 0.30**2 / (3 * len(models)) * sum(b @ b.T for b in models)
        self.baseline = gls(A, base)
        self.robust = gls(A, full)
        # Contrast the local motions with the displacement and whiten under no companion.
        contrast = np.column_stack([-A[2:], np.eye(dim - 2)])
        self.scale = np.linalg.solve(
            np.linalg.cholesky(contrast @ base @ contrast.T), contrast
        )
        self.dim = dim

    def labels(self, y, axis, scale):
        inputs = y[:, : self.dim]
        residual = inputs @ self.scale.T
        strength = np.einsum("ij,ij->i", residual, residual)
        v0 = vec(inputs @ self.baseline.T)
        v1 = vec(inputs @ self.robust.T)
        drift = vec(inputs[:, 2:4]) - vec(inputs[:, :2])
        # The final bit asks whether the velocity projects more along or across the anomaly.
        along = abs(scalar(drift, v1)) > 0.7071067811865476 * abs(v1) * abs(drift)
        a = plain(v0, axis, scale)
        b = index(abs(v1) * scale, 18, 0.10)
        direction = (abs(scalar(v1, axis)) > 0.7071067811865476 * abs(v1)).astype(
            np.int64
        )
        h = (strength > 42.0).astype(np.int64) + (strength > 170.0)
        large = 192 + 72 * h + 4 * b + 2 * direction + along
        return np.where(strength < 9.5 if self.dim == 6 else strength < 6.0, a, large)


class Scores:
    def __init__(self, pair):
        self.pair = pair
        self.active = Fit(pair, 6)
        self.partial = Fit(pair, 4)
        subset = [0, 1, 4, 5]
        c = pair.velocity_cov[np.ix_(subset, subset)]
        self.rejected = gls(pair.axes[subset], c)

    def variables(self, r):
        pos = vec(r[:, 4:6])
        radius = abs(pos)
        axis = pos / radius
        scale = np.sqrt(radius) / V
        old = U * vec(r[:, 2:4])
        recent = U * vec(r[:, 6:8])
        chord = U / self.pair.span * (pos - vec(r[:, :2]))
        return pos, radius, axis, scale, old, recent, chord

    def label(self, r, *, include_uncut=False):
        pos, radius, axis, scale, old, recent, chord = self.variables(r)
        hpos = vec(r[:, :2])
        clean = abs(recent) * scale <= D["speed_gate"]
        has = np.isfinite(recent)
        require(
            np.all(np.isfinite(r[:, :6]))
            and np.all(radius > 0)
            and np.array_equal(np.isfinite(r[:, 6]), np.isfinite(r[:, 7])),
            "data",
        )
        # The counterfactual uncensored statistic is calculated on a separate view.
        out = {}
        if include_uncut:
            require(has.all(), "full return unavailable")
            out["uncut"] = self.active.labels(r @ self.pair.motion.T, axis, scale)
        g = np.where(clean, recent, 0.0 + 0.0j)
        y = np.column_stack(
            [chord.real, chord.imag, g.real, g.imag, old.real, old.imag]
        )
        out["old"] = index(abs(old) * np.sqrt(abs(hpos)) / V, 32, 0.25)
        out["new"] = np.where(clean, plain(g, axis, scale), 192)
        out["chord"] = plain(chord, axis, scale)
        diff = (old + g) * 0.5 - chord
        n = 1j * diff / np.maximum(abs(diff), 1.0e-100)
        n = np.where(diff == 0, 1.0, n)
        out["across"] = np.where(
            clean, index(abs(scalar(n, chord)) * scale, 32, 0.045), 32
        )
        # With G suppressed, the old slope and chord are still returned.
        lost = 408 + index(abs(chord) * scale, 32, 0.055)
        out["without"] = np.where(clean, self.partial.labels(y, axis, scale), lost)
        profile = vec(y[:, [0, 1, 4, 5]] @ self.rejected.T)
        align = abs(scalar(profile, axis))
        flags = (align > 0.5 * abs(profile)).astype(np.int64) + (
            align > 0.8660254 * abs(profile)
        )
        old_loss = 408 + 3 * index(abs(profile) * scale, 32, 0.055) + flags
        out["fit"] = np.where(clean, self.active.labels(y, axis, scale), old_loss)
        return clean, out
