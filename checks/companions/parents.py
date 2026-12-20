"""The first-survey simulator and the aperture-cap calculation."""

from math import pi
import math
import numpy as np
import model as g

V = g.V
GRID = np.linspace(0.0, 0.50, 129)


def world(rng, n):
    # Pericenter and quadrature axes. Project, condition on apparent
    # radius by log scale, and retain the finite support.
    E = g.eccentric(
        rng.uniform(-math.pi, math.pi, n), e := 0.9 * np.sqrt(rng.uniform(size=n))
    )
    p, q = g.plane(rng, n)
    p, q = g.sky(p), g.sky(q)
    j = np.sqrt(1 - e * e)
    X = (np.cos(E) - e) * p + (j * np.sin(E)) * q
    r = 8000 * np.exp(rng.uniform(0, math.log(1.5), n))
    a = r / abs(X)
    v = V / np.sqrt(a) * (-np.sin(E) * p + (j * np.cos(E)) * q) / (1 - e * np.cos(E))
    keep = (a >= 3800) & (a <= 125000)
    v *= X.conjugate() / abs(X)
    unit = np.exp(2j * math.pi * rng.random(n)) * np.sqrt(
        1 - rng.uniform(-1, 1, n) ** 2
    )
    noise = 0.045 * (rng.normal(size=n) + 1j * rng.normal(size=n))
    return r, v, keep, unit, noise


def independent(N):
    """Direct orbit draws for the response at 129 amplitudes."""
    rng = np.random.default_rng(7302457)
    pairs = np.zeros((2, len(GRID), 2), dtype=np.int64)
    accepted = 0
    for _ in range(N // 32768):
        r, v, keep, unit, noise = world(rng, 32768)
        accepted += int(keep.sum())
        scale = np.sqrt(r) / V
        chance = keep & (r**3 < 8000**2 * 12000)
        for i, d in enumerate((1.0, 1.15)):
            w = (d * v + noise) * scale
            s = unit * scale
            for t, j in enumerate(GRID):
                z = w + j * s
                x = z.real * z.real
                y = z.imag * z.imag
                y2 = x + y
                mark = (y2 >= 0.75**2) | ((y2 >= 0.6**2) & (y >= x))
                mark &= (y2 < 1.35**2) | (y >= (3 - 2 * math.sqrt(2)) * x)
                above = y2 > 1.5**2
                pairs[i, t, 0] += np.count_nonzero(mark & ~above & keep)
                pairs[i, t, 1] += np.count_nonzero(chance & above)
    return dict(accepted=accepted, counts=pairs.tolist())


def chord(a, e, E, z, phi, d):
    """Short outer chord, solved in increments about the central eccentric anomaly."""
    x = 1 - e * np.cos(E)
    j = np.sqrt(1 - e * e)
    dm = pi * g.D * d / a**1.5

    def offset(v):
        step = v / x
        for _ in range(4):
            mid = E + 0.5 * step
            delta = step - 2 * e * np.cos(mid) * np.sin(0.5 * step) - v
            step -= delta / (1 - e * np.cos(E + step))
        g.require(np.max(abs(delta)) < 5e-13, "eccentric increment")
        return step

    ep, em = offset(dm), offset(-dm)
    fac = 2 * a * np.sin(0.5 * (ep - em)) * g.U / g.D
    t = E + 0.5 * (ep + em)
    vx = -fac * np.sin(t)
    vy = fac * j * np.cos(t)
    cosine = (np.cos(E) - e) / x
    sine = j * np.sin(E) / x
    vr = vx * cosine + vy * sine
    vt = vy * cosine - vx * sine
    return np.sqrt(1 - z * z) * vr + vt * (z * np.cos(phi) + 1j * np.sin(phi))


def occupancy(weights, blocks):
    """Mixture mass among geometric members. Integrate the type assignment exactly."""
    rng = np.random.default_rng(41305004)
    cells = np.zeros((84, 9), dtype=np.int64)
    kept = np.zeros((2, 84, 9), dtype=np.int64)
    for _ in range(blocks):
        n = 65536
        e, E = g.times(rng, n)
        z = rng.random(n)
        phi = rng.uniform(0, 2 * pi, n)  # angle in the orbital plane
        t = (g.LO - g.MARGIN) * np.exp(g.WIDTH * rng.random(n))
        a = t / ((1 - e * np.cos(E)) * np.sqrt(1 - z * z))
        good = (a >= g.A) & (a <= g.B)
        layer = g.knot(e) + np.clip(
            np.floor(np.log(a / g.A) / g.GAP + rng.random(n)).astype(int), 0, 20
        )
        pos, vel, err = g.inner_marks(rng, n)
        noise = 0.045 * (rng.normal(size=n) + 1j * rng.normal(size=n))
        outer = [chord(a, e, E, z, phi, d) for d in (1.0, 1.15)]
        for i, j in enumerate(g.J):
            r = abs(t + err + j * pos)
            k = good & (r >= g.LO) & (r <= g.HI)
            cells[:, i] += np.bincount(layer[k], minlength=84)
            for w, d in enumerate(outer):
                accepted = k & (abs(d + j * vel + noise) * np.sqrt(r) <= 1.5 * V)
                kept[w, :, i] += np.bincount(layer[accepted], minlength=84)
    return dict(
        draws=blocks * 65536,
        reported=[float(np.sum(q * row)) for q, row in zip(weights, kept)],
        hidden_reported=[
            float(np.sum(q[:, 1:] * row[:, 1:])) for q, row in zip(weights, kept)
        ],
        eligible=[float(np.sum(q * cells)) for q in weights],
        hidden=[float(np.sum(q[:, 1:] * cells[:, 1:])) for q in weights],
    )
