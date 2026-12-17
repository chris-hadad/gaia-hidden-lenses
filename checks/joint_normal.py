"""Gaussian rectangles and supporting lines, with the entire outward error in the returned cut."""

import math
from functools import lru_cache

from analytic import D, ZERO, require
from bounds import Box
from candles import E, ln
from mixture import cdf, phi


def absolute(x):
    return max(abs(x.lo), abs(x.hi))


def rectangle(x, y, r):
    """Bivariate Phi using the Hermite expansion, with an L2 bound on the omitted tail."""
    a = absolute(r)
    require(a < D(".85") and max(absolute(x), absolute(y)) < 12, "rectangle range")
    sx = sy = E(0)
    hx = hy = E(1)
    u = term = r
    total = E(0)
    for k in range(1, 241):
        total += term * hx * hy
        tail = absolute(u * r) / 4
        if tail < D("1e-18"):
            break
        hx, sx = x * hx - (k - 1) * sx, hx
        hy, sy = y * hy - (k - 1) * sy, hy
        u *= r
        term *= r / (k + 1)
    require(tail < D("1e-14"), "Hermite tail")
    return (
        cdf(x) * cdf(y) + phi(x) * phi(y) * total + Box.around(ZERO, tail + D("1e-35"))
    )


def propose(a, r):
    """Newton search for one efficient point of tangency. Convergence is never assumed."""
    cp = lambda t: math.erfc(-t / math.sqrt(2)) / 2  # noqa: E731
    pdf = lambda t: math.exp(-t * t / 2) / math.sqrt(2 * math.pi)  # noqa: E731
    q = math.sqrt(1 - r * r)
    x = -1.45
    y = 0.6 if a > 0.15 else 1.45
    for _ in range(20):
        px, py = pdf(x), pdf(y)
        v, u = (y - r * x) / q, (x - r * y) / q
        dx, dy = px * cp(v), py * cp(u)
        density = px * pdf(v) / q
        dxx = -x * dx - r * density
        dyy = -y * dy - r * density
        F = cp(x) * cp(y) - 0.05
        hx = hy = 1.0
        sx = sy = 0.0
        p = r
        for k in range(1, 70):
            F += px * py * p * hx * hy
            hx, sx = x * hx - (k - 1) * sx, hx
            hy, sy = y * hy - (k - 1) * sy, hy
            p *= r / (k + 1)
        G = dy - a * dx
        j1 = density - a * dxx
        j2 = dyy - a * density
        det = dx * j2 - j1 * dy
        require(abs(det) > 1e-10, "weak contact")
        if max(abs(F), abs(G)) < 1e-14:
            break
        change = [(-F * j2 + G * dy) / det, (F * j1 - G * dx) / det]
        damp = max(1, abs(change[0]), abs(change[1]))
        x += change[0] / damp
        y += change[1] / damp
    return E(str(round(x, 11))), E(str(round(y, 11)))


@lru_cache(maxsize=4096)
def support(a, r):
    """Phi2(x,y;r) <= .05 whenever x+a y <= -g. Any finite tangent gives a bound."""
    require(a.lo > 0 and a.hi < 1 and absolute(r) < D(".85"), "positive tilt")
    x, y = propose(float(a.lo), float(r.lo))
    q = (1 - r.square()).sqrt()
    F = rectangle(x, y, r)
    dx = phi(x) * cdf((y - r * x) / q)
    dy = phi(y) * cdf((x - r * y) / q)
    require(dx.lo > 0 and F.lo > 0, "gradient")
    # If the probability exceeded .05 and x_actual+a*y_actual <= 0, each actual
    # coordinate would exceed -1.645, whence -1.645 < y_actual < 1.645/a.
    extent = Box(D("-1.645"), (E("1.645") / a).hi)
    mark = x + a * y + F * ln(E(".05") / F) / dx + (a - dy / dx) * (extent - y)
    return max(ZERO, -mark.lo)
