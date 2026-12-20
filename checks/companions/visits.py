"""Additional relative positions and line velocities, conditional on a common offset."""

from math import pi, sqrt
import numpy as np
import model as g
from model import require

L = 12.0
SIGPOS = 0.0075
SIGRV = 0.030
DX = 0.0025
J = g.subdivide(g.J)


def moves(rng, n, refined=False, joint=False):
    e, E = g.times(rng, n)
    z = rng.random(n)
    phi = rng.uniform(0, 2 * pi, n)
    t = (g.LO - g.MARGIN) * np.exp(g.WIDTH * rng.random(n))
    s = np.sqrt(1 - z * z)
    a = t / ((1 - e * np.cos(E)) * s)
    keep = (a >= g.A) & (a <= g.B)
    m = 2 if refined else 1
    node = np.floor(np.log(a / g.A) * m / g.GAP + rng.random(n)).astype(int)
    K = 20 * m + 1
    grid = g.subdivide(g.E_CUT) if refined else g.E_CUT
    index = node.clip(0, K - 1) + K * np.searchsorted(grid[1:-1], e, side="right")
    P = rng.uniform(40, 80, n)
    cos = rng.uniform(-1, 1, n)
    fac = np.exp(2j * pi * rng.random(n))
    angle = rng.uniform(-pi, pi, n)
    radial = fac * np.sqrt(1 - cos**2)
    tangent = fac * (cos * np.cos(angle) + 1j * np.sin(angle))
    along = np.stack((cos, -np.sqrt(1 - cos**2) * np.cos(angle)))
    rot = 2 * pi * 9 / P
    arm = g.radius(P, 1)
    delta = arm * radial
    at9 = arm * (np.cos(rot) * radial + np.sin(rot) * tangent)
    bent = at9 * (1 - np.cos(pi * L / P))
    rate = (
        2
        * g.U
        / L
        * arm
        * np.sin(pi * L / P)
        * (np.cos(rot) * tangent - np.sin(rot) * radial)
    )
    vz = (
        -4
        * pi
        * g.U
        / P
        * arm
        * np.sin(pi * L / P)
        * (np.cos(rot) * along[0] + np.sin(rot) * along[1])
    )
    centre = t + 0.02 * np.sqrt(rng.random(n)) * np.exp(2j * pi * rng.random(n))
    err = SIGPOS * (rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n)))
    dv = g.U / L * (err[2] - err[0])
    curve = err[1] - (err[2] + err[0]) / 2
    noise = SIGRV * (rng.normal(size=n) - rng.normal(size=n))
    # True three-dimensional outer motion. Sight-line separation points
    # along +z. Reflect both line readings together when testing a bias.
    rv = np.stack((s.astype(complex), z))
    tv = np.stack((z * np.cos(phi) + 1j * np.sin(phi), -s * np.cos(phi)))
    x = 1 - e * np.cos(E)
    j = np.sqrt(1 - e * e)
    ux = (np.cos(E) - e) / x
    uy = j * np.sin(E) / x
    p = ux * rv - uy * tv
    q = uy * rv + ux * tv

    def wide(d):
        w = 2 * pi * d / a**1.5

        def at(time):
            u = E + w * time / x
            mean = E - e * np.sin(E) + w * time
            for _ in range(4):
                u -= (u - e * np.sin(u) - mean) / (1 - e * np.cos(u))
            require(np.max(abs(u - e * np.sin(u) - mean)) < 1e-12, "wide solve")
            co, sn = np.cos(u), np.sin(u)
            pos = a * ((co - e) * p[0] + j * sn * q[0])
            line = a * w * g.U * (-sn * p[1].real + j * co * q[1].real) / (1 - e * co)
            return pos, line

        x0, z0 = at(3)
        x1, _ = at(9)
        x2, z2 = at(15)
        result = g.U / L * (x2 - x0) + dv, x1 - (x0 + x2) / 2 + curve, z2 - z0 + noise
        if joint:
            return result + ((z0 + z2) * 0.5,)
        return result

    res = index, keep, centre, delta, rate, bent, vz, [wide(d) for d in (1.0, 1.15)]
    if not joint:
        return res
    derivative = -np.sin(rot) * along[0] + np.cos(rot) * along[1]
    line_mean = 2 * pi * g.U / P * arm * derivative * np.cos(pi * L / P)
    return res + (line_mean, rng.normal(size=n) * SIGRV / sqrt(2), rng.normal(size=n))


def evaluate(obs, sgn, test, out):
    node, valid, centre, delta, vec, arm, vz, models, v0, noise, _ = obs
    for j, w in enumerate(J):
        X = centre + delta * w
        r = abs(X)
        mask = valid & (r >= 8000) & (r <= 12000)
        cols = node[mask]
        scale = 10 * np.sqrt(r) / g.V
        for i, (pm, cc, h, outer) in enumerate(models):
            motion = pm + w * vec
            planar = motion.real**2 + motion.imag**2
            dot = abs((motion * X.conjugate()).real) / r
            bend = cc + w * arm
            dz = h + w * vz
            u = outer + w * v0 + noise
            g2 = (bend.real**2 + bend.imag**2) / (0.0075**2 * 1.5) + dz * dz / (
                2 * 0.03**2
            )
            kind = (g2 > 3.5**2).astype(int) + (g2 > 81)
            line = -12 * dz / (8 * g.U)
            length = np.sqrt(abs(bend) ** 2 + line**2)
            normal = (motion * bend.conjugate()).real / length
            direction = line / length
            cost = (1 - test["scores"]) if i else test["scores"]
            lag = test["dual"][i] * (0.20 - float(j != 0))
            for k in range(out.shape[-1]):
                absolute = u + (DX * k) * sgn
                v = np.sqrt(planar + absolute * absolute)
                phi = (dot > 0.5 * v).astype(int) + (dot > sqrt(0.75) * v)
                along = abs(normal + direction * absolute)
                speed = scale * np.where(kind == 0, v, along)
                level = np.minimum(speed.astype(int), np.where(kind == 0, 14, 8))
                cell = phi + 3 * level + np.where(kind == 0, 0, 45 + 27 * (kind - 1))
                out[i, :, j, k] += np.bincount(
                    cols, weights=(cost[cell[mask]] + lag), minlength=328
                )
