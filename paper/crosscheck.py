"""Independent numerical audit, using SciPy. The proof uses certificate.py instead."""

from math import cos, sin, sqrt, radians, pi
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.signal import fftconvolve
from scipy.special import ndtr, roots_legendre

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "checks"))
from three_orbits import STATES, DAYS

ARMS = ((-56, -54, -52, -48, -46), (2, 4, -2, 6))
STEP = 0.1
T = np.arange(-220, 221)
FIRST = T[:, None] >= T[None, :]
LIGHT = 299792.458 * 86400 / 149597870.7
K = 0.01720209895
RAD = pi / 648000
FWHM = 2 / sqrt(8 * np.log(2))


def demand(condition, label):
    if not condition:
        raise ArithmeticError(label)


def physical(state):
    a, b, du, dv, d, w = state
    longitude = radians(8)
    latitude = radians(5)
    ex = np.array([-sin(longitude), cos(longitude), 0])
    ez = np.array(
        [cos(latitude) * cos(longitude), cos(latitude) * sin(longitude), sin(latitude)]
    )
    frame = np.array([ex, np.cross(ez, ex), ez])
    ray = np.array([a * RAD, b * RAD, 1.0])
    q = np.linalg.norm(ray)
    n = ray @ frame / q
    p = np.array([1.0, 0.0, 0.0]) + d * n
    drift = np.array([0.0, K, 0.0]) + np.array([du, dv, 0.0]) @ frame * RAD * d / q
    vel = (np.eye(3) - np.outer(n, n)) @ drift + w * K * n / sqrt(np.linalg.norm(p))

    def motion(t, y):
        return np.r_[y[3:], -(K**2) * y[:3] / np.linalg.norm(y[:3]) ** 3]

    sols = [
        solve_ivp(
            motion,
            (0, end),
            np.r_[p, vel],
            method="DOP853",
            dense_output=True,
            rtol=3e-14,
            atol=1e-15,
            max_step=7,
        )
        for end in (-60, 366)
    ]
    demand(all(s.success for s in sols), "force integration")

    def position(t):
        psi = t * (2 * pi + K)
        ob = radians(23.44)
        lat = radians(33)
        rot = np.array([[1, 0, 0], [0, cos(ob), sin(ob)], [0, -sin(ob), cos(ob)]])
        site = rot @ np.array([cos(lat) * cos(psi), cos(lat) * sin(psi), sin(lat)])
        eye = np.array([cos(t * K), sin(t * K), 0.0]) + 6371 / 149597870.7 * site

        def diff(u):
            return sols[int(u >= 0)].sol(u)[:3] - eye

        emit = brentq(
            lambda u: u + (np.linalg.norm(diff(u)) - d) / LIGHT - t,
            t - 1,
            t + 1,
            xtol=1e-14,
        )
        z = frame @ diff(emit)
        return z[:2] / (RAD * z[2])

    return position


def observations():
    bodies = list(map(physical, STATES))
    positions = np.stack([f(365) for f in bodies])
    demand(
        np.linalg.norm(positions[2] - positions[1]) < 1e-6
        and np.linalg.norm(positions[0] - positions[1]) > 20.99,
        "discs",
    )
    amp = 5 * 10 ** (-0.4) / np.sum(np.diff(ndtr((np.arange(14) - 6.5) / FWHM)) ** 2)
    data = {}
    for day in DAYS:
        coords = np.array(
            [
                [[f(day + (t + shift) / 86400) for t in [-10, 0, 10]] for f in bodies]
                for shift in [0, -15]
            ]
        )
        center = np.floor(np.mean(coords, axis=2) + 0.5).astype(int)
        axes = []
        for axis in range(2):
            v = center[:, :, axis]
            edge = np.arange(v.min() - 6, v.max() + 8) - 0.5
            z = (edge - coords[:, :, :, axis, None]) / FWHM
            weights = np.diff(ndtr(z), axis=-1)
            axes.append(weights * (abs(edge[1:] - 0.5 - v[:, :, None, None]) <= 6))
        img = amp / 3 * np.einsum("ntia,ntib->ntab", *axes).reshape(2, 3, -1)
        change = img[0, 1:] - img[0, 0]
        gram = change @ change.T
        avg = -np.diag(gram) * 0.5
        data[day] = (
            gram,
            {
                k: avg + (val - img[0, 0]) @ change.T
                for k, val in [
                    ("nominal", img[0]),
                    ("early", img[1]),
                    ("dim", img[0] * 10 ** (-0.004)),
                ]
            },
        )
    return data


def law(gram, mean, down=False):
    # Plackett's identity, integrated with r = sin(theta).
    s = np.sqrt(np.diag(gram))
    angle = np.arcsin(gram[0, 1] / np.prod(s))
    grid = STEP * (np.arange(-180, 182) - (0 if down else 0.5))
    x, y = (grid[None, :] - mean[:, None]) / s[:, None]

    def window(z):
        return slice(
            max(0, int(np.searchsorted(z, -10)) - 1),
            min(len(z), int(np.searchsorted(z, 10)) + 1),
        )

    a0, b0 = window(x), window(y)
    x = x[a0, None]
    y = y[None, b0]
    cdf = ndtr(x) * ndtr(y)
    xs, ws = roots_legendre(22)
    for a, w in zip(xs, ws, strict=True):
        t = angle * (1 + a) / 2
        cdf += (
            w
            * angle
            / (4 * pi)
            * np.exp(-0.5 * (x * x + ((y - x * sin(t)) / cos(t)) ** 2))
        )
    out = np.diff(np.diff(cdf, axis=0), axis=1)
    demand(out.min() > -5e-14 and abs(out.sum() - 1) < 2e-9, "integral")
    matrix = np.zeros((361, 361))
    matrix[a0.start : a0.stop - 1, b0.start : b0.stop - 1] = np.maximum(out, 0)
    return matrix


def forward(kernels, arms):
    """Propagate forward probability, branching on both accumulated scores."""
    init = np.zeros((441, 441))
    init[220, 220] = 1
    current = {0: init}
    for taken in range(5):
        nxt = {}
        for a, values in current.items():
            for side, mask in enumerate((FIRST, ~FIRST)):
                if not taken and side:
                    continue
                index = a if not side else taken - a
                j = a + int(not side)
                transition = kernels[arms[side][index]]
                nxt[j] = nxt.get(j, 0) + fftconvolve(
                    values * mask, transition, mode="same"
                )
        current = nxt
    return float(sum(current.values())[(T[:, None] >= 31) | (T[None, :] >= 26)].sum())


def audit():
    data = observations()
    from inputs import dataset
    from cells import lower, P

    grams, shifts, _ = dataset()
    worst = 0.0
    err = 0.0
    checked = 0

    def compare(ref, proposed):
        nonlocal err, checked
        gap = np.sum(abs(ref - proposed / P))
        err = max(err, float(gap))
        checked += 1
        demand(gap < 3.1e-7, "transition disagreement")
        return ref

    for day, (g, means) in data.items():
        x, y, c = map(float, grams[day])
        worst = max(worst, float(abs(g - [[x, c], [c, y]]).max()))
        for key in shifts:
            if day in shifts[key]:
                e = np.array(shifts[key][day], dtype=float)
                worst = max(worst, float(abs(means[key] - means["nominal"] - e).max()))
    demand(worst < 4e-10, "projection")
    print("max projection error", worst, flush=True)
    answers = {}
    base = []
    for mode in ["nominal", "early", "dim", "missing"]:
        row = []
        sets = (ARMS[0][1:] + (-44,), ARMS[1]) if mode == "missing" else ARMS
        key = mode if mode != "missing" else "nominal"
        for state in range(3):
            if mode == "missing":
                kernels = base[state].copy()
                days = (-44,)
            else:
                kernels = {}
                days = sum(sets, ())
            for d in days:
                g, m = data[d]
                shift = (0, 0) if key == "nominal" else shifts[key][d][state]
                kernels[d] = compare(
                    law(g, m[key][state]), lower(grams[d], state, False, shift)
                )
            row.append(forward(kernels, sets))
            if mode == "nominal":
                base.append(kernels)
        answers[mode] = row
        print(mode, row, flush=True)
    kernels = [
        compare(law(g, m["nominal"][0], True), lower(grams[d], 0, True))
        for d, (g, m) in data.items()
    ]
    z = np.exp(T * 0.1)
    v = np.minimum(1, (0.525 * z[:, None] + 0.475 * z[None, :]) / 8.6)
    for _ in range(4):
        w = np.ones_like(v)
        for k in kernels:
            np.minimum(w, fftconvolve(v, k[::-1, ::-1], mode="same"), out=w)
        v = w
    print("four", v[220, 220], "max kernel L1", err, "total", checked)
    demand(checked == 127 and v[220, 220] > 0.03562, "lower bound")
    recorded = {
        "nominal": [979878, 80171811, 80205406],
        "early": [1015099, 79841938, 80876909],
        "dim": [1025014, 79720526, 79728041],
        "missing": [1042966, 76312302, 80040987],
    }
    for key, values in recorded.items():
        demand(
            max(abs(np.array(values) / 1.0e8 - answers[key])) < 0.000002,
            "five reads " + key,
        )
    demand(abs(v[220, 220] - 0.03562708) < 0.0000016, "four reads")
    return answers, float(v[220, 220])


if __name__ == "__main__":
    audit()
