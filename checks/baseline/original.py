"""Physical element and per-scan calculations for the independent controls. Orbit lengths in AU."""

from math import pi, sqrt
import numpy as np
from .common import require
from .fit_check import Instrument

RAD = 2 * pi
MAS = 1 / 0.15
U = 4.74047


def anomaly(M, e):
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(9):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    require(np.max(abs(E - e * np.sin(E) - M)) < 1e-12, "orbit solve")
    return E


def orientation(node, inc, arg):
    rotation = np.exp(1j * RAD * node)
    cos_i = 2 * inc - 1
    c = np.cos(RAD * arg)
    s = np.sin(RAD * arg)
    return rotation * (c + 1j * cos_i * s), rotation * (-s + 1j * cos_i * c)


def wide_elements(u, shape="thermal", size="log"):
    a = 3800 * np.exp(np.log(125000 / 3800) * u[0])
    if size == "steep":
        a = 1 / (1 / 3800 - u[0] * (1 / 3800 - 1 / 125000))
    e = {
        "thermal": 0.9 * np.sqrt(u[1]),
        "uniform": 0.9 * u[1],
        "high": 0.89 + u[1] * 0.01,
        "round": u[1] * 0.0,
    }[shape]
    M = RAD * u[2]
    A, B = orientation(*u[3:6])
    return a, e, M, A, B


def project(elements, t, clock):
    a, e, M, A, B = elements
    mean = M[:, None] + (RAD * clock / a**1.5)[:, None] * t
    E = anomaly(mean, e[:, None])
    return (a * A)[:, None] * (np.cos(E) - e[:, None]) + (a * np.sqrt(1 - e * e) * B)[
        :, None
    ] * np.sin(E)


def solve_mass(period, j, high):
    r = (0.6 * period**2) ** (1 / 3)
    target = j * 5.5 / (2 * U * np.sin(pi * 5.5 / period))
    lo = np.where(high, 1.0, 0.0)
    hi = np.where(high, 0.7, 0.45)
    for _ in range(46):
        q = (lo + hi) / 2
        offset = r * (q / (1 + q) - q**4 / (1 + q**4))
        lo, hi = np.where(offset < target, q, lo), np.where(offset < target, hi, q)
    q = (lo + hi) / 2
    require(
        np.max(abs(r * (q - q**4) / ((1 + q) * (1 + q**4)) - target)) < 5e-12,
        "mass branches",
    )
    return r, q


def inner(u, t, P, b, J, active, aligned=False, passband=4):
    high = u[12] < 0.5
    a, q = solve_mass(P, J, high)
    A, B = orientation(u[3] if aligned else u[8], u[4] if aligned else u[9], u[10])
    F = anomaly(RAD * u[7, :, None] + (RAD / P)[:, None] * t, b[:, None])
    y = (a * A)[:, None] * (np.cos(F) - b[:, None]) + (a * np.sqrt(1 - b * b) * B)[
        :, None
    ] * np.sin(F)
    primary = q / (1 + q)
    secondary = primary - 1
    light = q[:, None] ** passband
    photo = (primary[:, None] * y + light * secondary[:, None] * y) / (1 + light)
    return np.where(active[:, None], photo, 0.0), np.where(active[:, None], abs(y), 0.0)


def split_noise(rng, n, inst):
    return [
        rng.normal(size=(3, n, len(w.t))) for w in (inst.old, inst.new)
    ], rng.normal(size=(8, n))


def measure(inst, r, light, noise, extra, *, include_truth=False):
    """Fit each star before subtracting. All scan measurements in mas."""
    normals, tail = noise
    answer = []
    observed = []
    j = 0
    for i, w in enumerate((inst.old, inst.new)):
        span = slice(j, j + len(w.t))
        j += len(w.t)
        phot = light[:, span]
        wide = r[:, span]
        sys = (w.year - inst.new.epoch) * (0.28 + 0.16j)
        primary = (0.4 * wide + phot + sys) * MAS
        secondary = (-0.6 * wide + sys) * MAS
        coefficients = []
        raws = []
        for a, path in enumerate((primary, secondary)):
            rows = (path * np.conj(w.slits)).real
            rows += w.parallax * (6.67 - 0.004 * a)
            err = normals[i]
            col = sqrt(0.12) * err[2] + sqrt(0.88) * err[a]
            rows += w.rms * extra * col
            if w.kind == "long":
                rows += 0.085 * tail[6 + a, :, None] * w.chromatic
            raws.append(rows)
            z = rows @ w.B.T
            if not i:
                z[:, 2:] += 0.2 * tail[a * 2 : 2 + a * 2].T
            coefficients.append(z)
        observed.append(raws[0] - raws[1])
        answer.append(coefficients[0] - coefficients[1] + tail[4:6].T @ w.trend.T)
    sol = np.column_stack(answer)
    return (sol, observed) if include_truth else sol


def sample(u, noise, params, kind):
    inst = Instrument(kind)
    r = project(wide_elements(u), inst.times, 1.15)
    hidden = u[6] < params["incidence"]
    P, b, J = [
        np.full(len(hidden), params[key], dtype=float) for key in ("P", "e", "J")
    ]
    x, separation = inner(u, inst.times, P, b, J, hidden)
    require(separation.max() < 18, "resolved")
    return measure(inst, r, x, noise, 1.0), hidden
