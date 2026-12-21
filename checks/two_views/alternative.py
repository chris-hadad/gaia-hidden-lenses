"""An independent grid, observer clock and correlated noise calculation."""

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import roots_legendre

NAMES = ("earth", "scan", "k2", "spitzer")
PARAMS = {
    "earth": (365.25, 0.0, 110.0, 0.018, 0.004, 3.0),
    "scan": (365.25, 0.0, 44.0, 0.32, 0.12, 10.0),
    "k2": (372.5, -52.7, 1740.0, 0.2, 0.02, 2.0),
    "spitzer": (373.0, -94.4, 180.0, 0.05, 0.02, 2.0),
}
LT = 149597870.7 / 299792.458 / 86400.0


def chronology(k, mask="ordinary"):
    if k == "earth":
        t = np.array(
            [year * 365.25 + day for year in (-1, 0, 1, 2) for day in range(-110, 111)]
        )
        groups = np.repeat(np.arange(4), 221)
        idx = [i for i in range(884) if i % 9 not in (6, 7, 8) and i % 37 != 4]
    elif k == "scan":
        days = [-124.0, -95.0, -66.0, -39.0, 38.0, 55.0, 86.0, 108.0]
        t = np.array(
            [
                year * 365.25 + d + h
                for year in (-1, 0, 1, 2)
                for d in days
                for h in (0.0, 0.074)
            ]
        )
        groups = np.repeat(np.arange(4), 16)
        idx = [i for i in range(64) if i % 11 != 4]
    elif k == "k2":
        t = np.array(
            [
                a + (b - a) * j / (n - 1) - 7560.5
                for a, b, n in ((7501.10, 7527.44, 1290), (7531.32, 7572.44, 2022))
                for j in range(n)
            ]
        )
        groups = np.where(t < -30, 0, np.where(t <= 0, 1, 2))
        idx = [
            i
            for i, x in enumerate(t)
            if i % 13 != 3 and i % 41 != 2 and not -27.5 <= x <= -26.5
        ]
    elif k == "spitzer":
        t = np.arange(-1, 30, dtype=float)
        groups = np.zeros(31, int)
        idx = [i for i in range(31) if i not in (3, 14, 25)]
    else:
        raise ValueError(k)
    if mask == "full":
        idx = list(range(len(t)))
    if mask == "late" and k in ("k2", "spitzer"):
        idx = [i for i in idx if t[i] >= (-28 if k == "k2" else 10)]
    if mask == "gap" and k in ("k2", "spitzer"):
        idx = [i for i in idx if abs(t[i] + 10) > 6]
    return t[idx], groups[idx], np.array(idx)


def design(name, t, indices, g, degree=1):
    if name == "scan":
        z = np.exp(1j * (np.floor(indices / 2) * 2.39996323 + (indices % 2) * 0.012))
        return np.c_[z.real, z.imag, z.real * t / 365.25, z.imag * t / 365.25]
    x = []
    for j in np.unique(g):
        draw = g == j
        z = t[draw]
        u = (t - z.mean()) / (z[-1] - z[0])
        for k in range(degree + 1):
            x.append(u**k * draw)
        if name == "k2":
            ang = 2 * np.pi * (t * 24 / 6.5 + 0.025 * np.sin(t))
            for order in range(1, 4):
                phasor = np.exp(1j * ang * order)
                x.extend(
                    [draw * phasor.imag * (-1 if j == 2 else 1), draw * phasor.real]
                )
            x.append(draw * np.cos(2 * np.pi * t / 16.7 + 0.7))
    return np.array(x).T


def projected(k, t, beta=-5.0, phase=0.0):
    p, offset = PARAMS[k][:2]
    distance = (p / 365.25) ** (2 / 3) * (1.01 if k == "scan" else 1.0)
    b = np.deg2rad(beta)

    def vector(y):
        return distance * np.exp(
            1j * (np.deg2rad(90 + offset + phase) + 2 * np.pi * ((y - 93.6) / p))
        )

    # Solve reception + R dot n / c = arrival by bisection.
    lo, hi = t - 0.02, t + 0.02
    for _ in range(46):
        v = (lo + hi) * 0.5
        advance = v + LT * np.cos(b) * vector(v).real < t
        lo = np.where(advance, v, lo)
        hi = np.where(advance, hi, v)
    pos = vector((lo + hi) / 2)
    return pos.imag - 1j * np.sin(b) * pos.real


class Independent:
    def __init__(
        self, k, order=7, mask="ordinary", degree=1, noise=None, clock=0.0, beta=-5.0
    ):
        self.k = k
        t, g, j = chronology(k, mask)
        self.times = t
        self.index = j
        self.x = design(k, t, j, g, degree)
        q, w = roots_legendre(order)
        self.w = w / w.sum()
        self.t = t[:, None] + (clock + q * PARAMS[k][2] / 2) / 86400.0
        self.position = projected(k, self.t, beta)
        white, red, delay = noise or PARAMS[k][3:]
        self.c = red**2 * np.exp(-np.abs(t[:, None] - t) / delay)
        self.c.flat[:: len(t) + 1] += white * white
        self.chol = cholesky(self.c, lower=True, check_finite=True)
        self.z = self.white(self.x)

    def white(self, y):
        return solve_triangular(self.chol, y, lower=True)

    def project(self, y):
        ans = self.white(y)
        return ans - self.z @ np.linalg.lstsq(self.z, ans, rcond=None)[0]
