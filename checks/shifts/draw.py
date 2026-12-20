"""Reproduce the one depth forecast using Kepler increments."""

import numpy as np
from math import pi
from .common import require, data
from .orbits import D, U, V

C = D["depth"]
COUNT = C["hold_n"]
CLOCK = C["clock"]
SEED = C["hold_seed"]


def assignment():
    rng = np.random.default_rng(SEED)
    n = C["max_proposals"]
    unit = rng.random((12, n))
    gaussian = rng.standard_normal((19, n))
    return unit, gaussian


def original(u):
    R = 8005 + 35 * u[0]
    c = 0.40 + 0.02 * u[1]
    z0 = 0.09 + 0.02 * u[2]
    w0 = 0.29 + 0.02 * u[3]
    t_yr = (R * np.hypot(1.0, z0)) ** 1.5 / (2 * pi)
    length2 = (1 + z0 * z0) * CLOCK ** (4 / 3)
    z = np.sqrt(length2 - 1)
    v = z0 * w0 / (1 + z0 * z0)
    w = v * length2 / z
    b = 2 - (c * c + w * w) / length2
    parent = u[4] < (1.70 / b) ** 1.5
    angle = (2 * u[5] - 1) * pi
    sky = np.exp(2j * pi * u[6])
    sign = np.where(u[7] < 0.5, 1.0, -1.0)
    flip = np.where(u[8] < 0.5, 1.0, -1.0)

    def at(t):
        m = angle + t * b**1.5 / t_yr
        left = m - pi
        right = m + pi
        for _ in range(53):
            q = (left + right) / 2
            front = q + (b - 1) * np.sin(q) + v * np.sqrt(b) * (1 - np.cos(q)) < m
            left = np.where(front, q, left)
            right = np.where(front, right, q)
        q = (left + right) / 2
        y = np.sin(q) / np.sqrt(b)
        f = 1 - (1 - np.cos(q)) / b
        g = y + v * (1 - f)
        r = (1 + (b - 1) * np.cos(q)) / b + v * y
        return (
            R * sky * (f + 1j * sign * g * c),
            R * flip * (z * f + w * g),
            R * U / t_yr * flip * (-y * z + (np.cos(q) + v * y) * w) / r,
        )

    return parent, at


def observe(u, g, at, parent, audit=False):
    disk = 0.02 * np.sqrt(u[9])
    th = 2 * pi * u[10]
    error = disk * (np.cos(th) + 1j * np.sin(th)) if audit else disk * np.exp(1j * th)
    X = at(0)[0] + error
    # The filler is always outside even including center noise. No report other than outside.
    use = parent & (abs(X) >= 8000) & (abs(X) <= 12000)
    ii = np.flatnonzero(use)[:COUNT]
    require(len(ii) == COUNT, "forecast failed on supply")
    t0, t1 = at(-2.75)[0], at(2.75)[0]
    err = 0.045 * (g[0] + 1j * g[1])
    if audit:
        a, b = t0 - err * 2.75 / U, t1 + err * 2.75 / U
        bow = abs(X - (a + b) / 2)
        vel = (b - a) * U / 5.5
    else:
        bow = abs(X - (t0 + t1) / 2)
        vel = (t1 - t0) * U / 5.5 + err
    r = abs(X[ii])
    require(bow[ii].max() < 0.10, "curvature")
    release = abs(vel[ii]) <= 1.5 * V / np.sqrt(r)
    keep = u[11, ii] < 0.8
    x3, _, v3 = at(3)
    x9, depth, _ = at(9)
    x15, _, v15 = at(15)
    sky = np.array([x3, x9, x15])[:, ii] + 0.0075 * (g[2:5, ii] + 1j * g[5:8, ii])
    b = np.where(ii % 2 == 0, 1, -1) * (0.13 + 0.00001 * (ii % 40))
    rv = np.array([v3[ii], v15[ii]]) + b + 0.03 * g[8:10, ii]
    chosen = data("draw")
    width = chosen["ideal_coordinate_sd"]
    if audit:
        # Alternating factors are odd. Of the four nuisance columns only time is odd.
        f = np.array([1, -1] * 4)
        t = (np.arange(8) - 3.5) * 0.5
        y = f + t * (2 / 10.5)
        weights = y / np.dot(y, f)
        true = depth[ii] / 150**2 * (1.0e6 / 206264.806247)
        parallax = weights @ (f[:, None] * true + width * g[10:18, ii])
    else:
        weights = np.array(chosen["fit_weights"])
        true = 1.0e6 * depth[ii] / (206264.806247 * 150**2)
        parallax = true + width * (weights @ g[10:18, ii])
    used = (abs(parallax) > chosen["chosen"]["cut"]) & keep
    return dict(
        parent=parent,
        use=use,
        slot=ii,
        release=release,
        keep=keep,
        hit=used,
        X=X[ii],
        vel=vel[ii][release],
        bow=bow[ii],
        sky=sky[:, keep],
        rv=rv[:, keep],
        depth=true,
        parallax=parallax[keep],
    )
