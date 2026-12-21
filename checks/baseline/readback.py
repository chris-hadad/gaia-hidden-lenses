"""Second physical path and independent label checks on returned relative measurements."""

from math import pi
import numpy as np
from .common import require
from .response import Pair, U

DIST = 0.15


def position(omega, ascending, eye, M, ecc):
    """Bisection in mean anomaly and a 3D rotation of the two plane coordinates."""
    low = M - ecc[:, None]
    high = M + ecc[:, None]
    for _ in range(49):
        x = (low + high) / 2
        mask = x - ecc[:, None] * np.sin(x) < M
        low = np.where(mask, x, low)
        high = np.where(mask, high, x)
    f = np.stack(
        [np.cos(x) - ecc[:, None], np.sqrt(1 - ecc**2)[:, None] * np.sin(x)], axis=1
    )
    c, s = np.cos(omega), np.sin(omega)
    u, v = np.cos(ascending), np.sin(ascending)
    r = np.stack([np.column_stack([c, -s]), np.column_stack([s, c])], axis=1)
    matrix = np.stack(
        [np.column_stack([u, -v * eye]), np.column_stack([v, u * eye])], axis=1
    )
    return (matrix @ r) @ f


def reconstruct(u, noise, params, kind):
    inst = Pair(kind)
    w = inst.times
    a = 3800 ** (1 - u[0]) * 125000 ** u[0]
    wide = position(
        2 * pi * u[5],
        2 * pi * u[3],
        2 * u[4] - 1,
        2 * pi * (u[2, :, None] + 1.15 * w / np.sqrt(a[:, None] ** 3)),
        np.sqrt(0.81 * u[1]),
    )
    hidden = u[6] < params["incidence"]
    light = position(
        2 * pi * u[10],
        2 * pi * u[8],
        2 * u[9] - 1,
        2 * pi * (u[7, :, None] + w / params["P"]),
        np.full(len(a), params["e"]),
    )
    d = 5.5 * params["J"] / (2 * 4.74047 * np.sin(5.5 * pi / params["P"]))
    sky = (a[:, None, None] * wide + d * hidden[:, None, None] * light) / DIST
    values = np.einsum("itj,njt->ni", inst.K, sky)
    normal, extra = noise
    for i, p in enumerate(inst.windows):
        j = 4 * i
        err = (
            np.sqrt(1 - 0.12)
            * (normal[i][0] - normal[i][1])
            * (p.stdev * {"early": 1.10, "short": 1.37, "long": 1.2}[p.kind])
        )
        values[:, j : j + 4] += err @ p.fit[:4].T
        if i == 0:
            values[:, 2:4] += 0.2 * (extra[:2] - extra[2:4]).T
        if p.kind == "long":
            values[:, j : j + 4] += (
                0.085 * (extra[6] - extra[7])[:, None] * (p.fit[:4] @ p.x[:, -1])
            )
        values[:, j : j + 2] += (p.epoch - 2017.5) * 0.006 * extra[4:6].T
        values[:, j + 2 : j + 4] += 0.006 * extra[4:6].T
    return values


def dot(x, y):
    return np.einsum("ij,ij->i", x, y)


def length(x):
    return np.hypot(x[:, 0], x[:, 1])


def group(v, delta, n):
    return np.clip(np.floor(v / delta).astype(int), 0, n - 1)


def angular(v, x, edges):
    return sum(
        (np.abs(dot(v, x)) > c * length(v) * length(x)).astype(int) for c in edges
    )


def raw_model(inst):
    """Recompute circular along-scan responses without using a catalog normal matrix."""
    T = inst.sep
    L = np.zeros((6, 8))
    L[0:2, 0:2] = -np.eye(2) / T
    L[0:2, 4:6] = np.eye(2) / T
    L[2:4, 6:8] = np.eye(2)
    L[4:, 2:4] = np.eye(2)
    L *= DIST * 4.74047
    clean = L @ inst.S @ L.T
    extended = clean.copy()
    for P in (40, 60, 80):
        c, s = np.cos(2 * pi * inst.times / P), np.sin(2 * pi * inst.times / P)
        gain = 0.3 * 5.5 / (2 * 4.74047 * np.sin(pi * 5.5 / P))
        T = inst.read(np.stack([c, 1j * c, s, 1j * s]) * gain / DIST) @ L.T
        extended += T.T @ T / 9
    return clean, extended


def solve(Y, W):
    L = np.linalg.cholesky(W)
    A = np.linalg.solve(L, np.tile(np.eye(2), (len(W) // 2, 1)))
    return (np.linalg.pinv(A) @ np.linalg.inv(L) @ Y).T


def code(inst, values, omit=False):
    """The input mask has already been applied. Each rejected velocity has two NaNs."""
    loc = values[:, 4:6]
    scale = np.sqrt(length(loc) * DIST) / (2 * pi * U)
    Z = (loc - values[:, :2]) * (4.74047 * DIST / inst.sep)
    G = values[:, 6:8] * (DIST * 4.74047)
    H = values[:, 2:4] * (DIST * 4.74047)
    rejected = ~np.isfinite(G[:, 0])
    require(np.array_equal(rejected, ~np.isfinite(G[:, 1])), "missing")
    keep = ~rejected
    C, F = raw_model(inst)
    D = np.column_stack([-np.eye(2), np.eye(2)])
    Dcov = D @ C[:4, :4] @ D.T
    delta = G - Z
    q = dot(delta, delta @ np.linalg.inv(Dcov))
    out = np.zeros(len(scale), dtype=int)
    y = np.column_stack([Z, G] if omit else [Z, G, H])
    d = y.shape[1]
    lo = keep & (q < 4.6)
    high = keep & ~lo
    w = solve(y[lo].T, C[:d, :d])
    out[lo] = 6 * group(length(w) * scale[lo], 0.05, 32) + angular(
        w, loc[lo], [0.20, 0.50, 0.75, 0.90, 0.975]
    )
    w = solve(y[high].T, F[:d, :d])
    side = dot(w, delta[high])
    cls = np.searchsorted([20.0, 65.0, 170.0], q[high])
    out[high] = (
        192
        + 216 * cls
        + 12 * group(length(w) * scale[high], 0.10, 18)
        + 2 * angular(w, delta[high], [0.75, 0.92])
        + 6 * (side > 0)
        + angular(w, loc[high], [0.75])
    )
    h = Z[rejected]
    if not omit:
        cols = [0, 1, 4, 5]
        h = solve(np.column_stack([h, H[rejected]]).T, C[np.ix_(cols, cols)])
    out[rejected] = (
        1056
        + 3 * group(length(h) * scale[rejected], 0.04, 48)
        + angular(h, loc[rejected], [0.50, 0.87])
    )
    return out


def gate(values):
    t = np.hypot(values[:, 4], values[:, 5]) * DIST
    g = np.hypot(values[:, 6], values[:, 7]) * DIST
    return (8000 <= t) & (t <= 12000), g * g * t <= (3 * pi) ** 2
