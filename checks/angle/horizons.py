"""Two explicit high-redshift experiments. Distance integrals in c/70 units, rulers in Mpc."""

from functools import lru_cache
import numpy as np
from scipy.optimize import brentq

from common import require
from early import L, BEND, STAR, DRAG, RADIATION, UNIT, TARGET_B, interval, limits
from profiles import turn, quadrature


@lru_cache(maxsize=32)
def mesh(lo, hi, kind):
    if kind == "z":
        # Real positive x, panel width below 4 percent of its left endpoint.
        cuts = np.geomspace(lo, hi, int(np.ceil(np.log(hi / lo) / np.log(1.038))) + 1)
        require(np.max(np.diff(cuts) / cuts[:-1]) < 0.04, "tail mesh")
    else:
        require(kind == "a" and lo == 0, "horizon mesh")
        cuts = np.linspace(0.0, hi, 33)
    t, w = quadrature(16)
    widths = np.diff(cuts)
    x = cuts[:-1, None] + widths[:, None] * (1 + t) / 2
    u = (widths[:, None] * w / 2).ravel()
    x = x.ravel()
    return x, u


def piece(lo, hi, m, q, grad=False):
    """Constant level q or the continued target (None)."""
    if q is not None and np.isposinf(q):
        require(not grad, "endpoint gradient")
        return 0.0
    x, w = mesh(lo, hi, "z")
    c = x**3
    h = (c * (m + RADIATION * x) + (turn(x) if q is None else q)) ** (-0.5)
    if not grad:
        return float(w @ h)
    a = -0.5 * w * h**3
    return float(w @ h), float(a @ c), float(a.sum())


GAMMA = 0.49 * RADIATION / (1 + 7 / 8 * (4 / 11) ** (4 / 3) * 3.044)


def sound(m, b, e, epoch, truncate=0.0):
    a, w = mesh(0.0, 1 / epoch, "a")
    if truncate:
        require(truncate > epoch, "truncation")
        a = 1 / truncate + (1 - epoch / truncate) * a
        w = w * (1 - epoch / truncate)
    q = 0.69991 * a**2.7 * np.exp(3.6 * (1 - a)) if e is None else e
    rate = m * a + RADIATION + q * a**4
    inertia = 1 + 0.75 * b * a / GAMMA
    vals = UNIT * w / np.sqrt(3 * rate * inertia)
    return float(vals.sum()), -0.5 * np.array(
        [
            (vals * a / rate).sum(),
            (vals * 0.75 * a / GAMMA / inertia).sum(),
            (vals * a**4 / rate).sum(),
        ]
    )


def rulers(law, m, b, e):
    """Return drag and photon radii and derivatives by m,b,e."""
    if law == "integrated":
        rd, g = sound(m, b, e, DRAG)
        rs, j = sound(m, b, e, STAR)
        require(rd > rs > 0, "horizon order")
        return rd, rs, g, j
    if law == "fixed":
        return 147.0, 147.0 / 1.02, np.zeros(3), np.zeros(3)
    require(law == "scaled", "ruler law")
    rd = 147.0 * (m / 0.30) ** (-0.23) * (b / TARGET_B) ** (-0.13)
    g = rd * np.array([-0.23 / m, -0.13 / b, 0])
    return rd, rd / 1.02, g, g / 1.02


def match(prefix, m, photon_radius, p, e, sign, goal):
    """Project a desired predicted angle onto a feasible interval for this fixed e."""
    low, h = limits(p, e, sign)
    outer = piece(BEND, STAR, m, e)

    def f(level):
        return piece(L, BEND, m, level)

    left, right = f(h), f(low)
    range_ = interval(left, right, prefix, outer, photon_radius / UNIT)
    chosen = np.clip(goal, *range_)
    need = 100 * photon_radius / UNIT / chosen - prefix - outer
    if chosen == range_[0] or need >= right:
        v = low
    elif chosen == range_[1] or need <= left:
        v = h
    else:
        upper = h
        if not np.isfinite(h):
            upper = 1.0
            while f(upper) > need and upper < 1e30:
                upper *= 4
        v = brentq(lambda x: f(x) - need, low, upper, xtol=1e-14, rtol=2e-15)
    actual = 100 * photon_radius / UNIT / (prefix + outer + f(v))
    require(abs(actual - chosen) < 1e-12, "angle inversion")
    return range_, float(v), float(actual)
