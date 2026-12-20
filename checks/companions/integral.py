"""Randomly translated Gaussian integrals, including the mass outside the disk."""

from math import pi
import math
import numpy as np
import model as g
from model import require

CAP = 1.034


def nodes(rng, limit, sigma, step=2.0):
    # Integrate out the two independent reflection signs. Each axis uses
    # a full translated lattice, including both signs on the interval.
    h = step * sigma
    ux, uy = rng.uniform(-0.5, 0.5, 2)
    width = int(np.ceil(limit / h + 0.5))
    v = np.arange(-width, width + 1) * h
    x, y = v + ux * h, v + uy * h
    return (x, y, (x[:, None] ** 2 + y**2 <= limit**2), sigma, step)


def evaluate(xy, weights, outside, rule):
    x, y, mask, sigma, h = rule

    def bell(axis, m):
        diff = (axis[:, None] - m) / sigma
        diff *= diff
        diff *= -0.5
        np.exp(diff, out=diff)
        return diff

    # Already unbiased even if only a subset of the four reflections
    # is used. Here the two signs must be symmetries of the full law.
    vx = bell(x, xy.real) + bell(x, -xy.real)
    vy = bell(y, xy.imag) + bell(y, -xy.imag)
    tab = (vx * weights) @ vy.T * (h * h / (8 * pi))
    inside = tab[mask]
    if outside is not None:
        return np.append(inside, np.sum(weights * outside))

    # Poisson summation on the entire lattice. Folded signs average the
    # two offset phases. Pool every point outside the disk into one atom.
    def all_mass(a, b):
        x0 = a[len(a) // 2] / sigma / h
        t = (2 * pi / (sigma * h)) * b
        co = np.cos(t)
        v = 2 * np.pi * x0
        g = np.exp(-2 * pi * pi / (h * h))
        return 1 + 2 * g * np.cos(v) * co + 2 * g**4 * np.cos(2 * v) * (2 * co * co - 1)

    if h != 2:
        raise ValueError("tail formula at step 2 only")
    total = weights @ (all_mass(x, xy.real) * all_mass(y, xy.imag))
    if total - inside.sum() < -1e-11:
        raise ArithmeticError("negative lost mass")
    return np.append(inside, max(0.0, total - inside.sum()))


def sqh(p, q):
    return float(np.sum((np.sqrt(p) - np.sqrt(q)) ** 2) / 2)


def batch(rng, n, cdfs):
    r = g.LO * math.exp(rng.random() * math.log(g.HI / g.LO))
    marks = g.sample(rng, n, r)
    rule = nodes(rng, 1.5 * g.V / math.sqrt(r), g.SIG)
    terms = []
    for d, cdf in zip((1.0, 1.15), cdfs):
        vel, w, j = g.conditional(marks, r, d, cdf)
        y = evaluate(vel, w, None, rule)
        require(np.all(y >= 0) and y.sum() < CAP, "velocity integration")
        terms.append(y)
    p, q = terms
    return (
        sqh(p, q),
        sqh(p[-1:], q[-1:]),
        p.sum(),
        q.sum(),
        p[-1],
        q[-1],
    )
