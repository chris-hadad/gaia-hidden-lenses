"""Artificial observing windows, correlation model and photometric fits."""

from dataclasses import dataclass
import numpy as np
from scipy.linalg import cholesky_banded, solve_banded

EPOCH = 7560.5
YEAR = 365.25
TAU = 2 * np.pi
NOISE = {
    "k2": (0.2, 0.02, 2.0),
    "spitzer": (0.05, 0.02, 2.0),
    "earth": (0.018, 0.004, 3.0),
    "scan": (0.32, 0.12, 10.0),
}


def grid(name):
    """Informative design dates, no actual sample or flags."""
    if name == "k2":
        t = (
            np.r_[
                np.linspace(7501.10, 7527.44, 1290), np.linspace(7531.32, 7572.44, 2022)
            ]
            - EPOCH
        )
        season = np.searchsorted([7529.0, 7560.5], t + EPOCH)
        duration = 29.0 / 1440.0
    elif name == "spitzer":
        t = np.arange(-1.0, 30.0)
        season = np.zeros(len(t), int)
        duration = 180 / 86400.0
    elif name == "earth":
        t = np.concatenate([np.arange(-110.0, 111.0) + i * YEAR for i in range(-1, 3)])
        season = np.floor(t / YEAR + 0.5).astype(int)
        duration = 110 / 86400.0
    elif name == "scan":
        # Eight offset pairs per season. One along-scan number each.
        t = np.array(
            [
                i * YEAR + day + d
                for i in range(-1, 3)
                for day in (-124, -95, -66, -39, 38, 55, 86, 108)
                for d in (0.0, 0.074)
            ]
        )
        season = np.floor(t / YEAR + 0.5).astype(int)
        duration = 44 / 86400.0
    else:
        raise ValueError(name)
    if np.min(np.diff(t)) < duration:
        raise ValueError("overlapping exposures")
    return t, season, duration


def measure_times(t, duration, order):
    if not 1 <= order <= 24:
        raise ValueError("exposure order")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    return t[:, None] + 0.5 * duration * nodes, weights / 2


def selected(name, mask="ordinary"):
    t, group, length = grid(name)
    j = np.arange(len(t))
    ok = np.ones(len(t), bool)
    if mask != "full":
        if name == "k2":
            ok = ((j * 7 + 5) % 13 != 0) & (j % 41 != 2) & (np.abs(t + 27) > 0.5)
        if name == "spitzer":
            ok = j % 11 != 3
        if name == "earth":
            ok = (j % 9 < 6) & (j % 37 != 4)
        if name == "scan":
            ok = j % 11 != 4
        if mask == "late" and name in ("k2", "spitzer"):
            ok &= t >= (-28.0 if name == "k2" else 10.0)
        elif mask == "gap" and name in ("k2", "spitzer"):
            ok &= np.abs(t + 10.0) > 6.0
        elif mask not in ("ordinary", "late", "gap"):
            raise ValueError(mask)
    return t[ok], group[ok], length, j[ok]


def scans(index):
    a = (2.39996323 * (index // 2) + 0.012 * (index % 2)) % TAU
    return np.stack([np.cos(a), np.sin(a)], axis=-1)


def design(name, t, g, index, degree=1, harmonics=3):
    if name == "scan":
        h = scans(index)
        return np.c_[h, h * t[:, None] / YEAR]
    cols = []
    for label in np.unique(g):
        z = g == label
        time = (t - np.mean(t[z])) / np.ptp(t[z])
        cols.extend([z * (time**j) for j in range(1 + degree)])
        if name == "k2":
            # A simple model for roll with a reversal, plus a slow background proxy.
            phi = TAU * (t * 24 / 6.5 + 0.025 * np.sin(t)) * (-1 if label == 2 else 1)
            for j in range(1, harmonics + 1):
                cols.extend([z * np.sin(j * phi), z * np.cos(j * phi)])
            cols.append(z * np.cos(TAU * t / 16.7 + 0.7))
    x = np.column_stack(cols)
    if np.linalg.matrix_rank(x) != x.shape[1] or x.shape[1] >= len(t):
        raise ValueError("insufficient calibration")
    return x


class Noise:
    """C = w² I + r² exp(-|dt|/tau). Whiten via a bidiagonal first difference."""

    def __init__(self, t, white, red, tau):
        if not white > 0 or red < 0 or not tau > 0 or not np.all(np.diff(t) > 0):
            raise ValueError("invalid noise or clock")
        self.t = t
        self.noise = white, red, tau
        a = np.r_[0.0, np.exp(-np.diff(t) / tau)]
        self.a = a
        diag = white**2 * (1 + a * a) + red**2 * (1 - a * a)
        self.band = cholesky_banded(
            np.vstack([diag, np.r_[-a[1:] * white**2, 0.0]]), lower=True
        )

    def whiten(self, y):
        b = np.array(y, dtype=float, copy=True)
        b[1:] -= self.a[1:].reshape((-1,) + (1,) * (b.ndim - 1)) * y[:-1]
        return solve_banded((1, 0), self.band, b)

    def adjoint(self, x):
        b = solve_banded(
            (0, 1), np.vstack([np.r_[0.0, self.band[1, :-1]], self.band[0]]), x
        )
        b[:-1] -= self.a[1:] * b[1:]
        return b

    def draw(self, z):
        b = self.band[0] * z
        b[1:] += self.band[1, :-1] * z[:-1]
        for i in range(1, len(b)):
            b[i] += self.a[i] * b[i - 1]
        return b


@dataclass
class Stream:
    name: str
    mask: str = "ordinary"
    degree: int = 1
    harmonics: int = 3
    noise: tuple = ()
    order: int = 3

    def __post_init__(self):
        t, group, dt, index = selected(self.name, self.mask)
        self.t, self.group, self.index, self.duration = t, group, index, dt
        self.times, self.weights = measure_times(t, dt, self.order)
        self.X = design(self.name, t, group, index, self.degree, self.harmonics)
        self.C = Noise(t, *(self.noise or NOISE[self.name]))
        self.Q, self.R = np.linalg.qr(self.C.whiten(self.X))
        if np.linalg.cond(self.R) > 1.0e6:
            raise ValueError("design condition")

    def residual(self, y):
        w = self.C.whiten(y)
        return w - self.Q @ (self.Q.T @ w)
