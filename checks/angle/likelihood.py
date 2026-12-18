"""Two independent reductions of the Gaussian likelihood bound. One target throughout."""

from math import sqrt, exp, log, pi
from functools import lru_cache
import numpy as np
from scipy.special import ndtr, ndtri
from scipy.integrate import quad
from common import require

GRAM_PAD = 0.00010
PROB_PAD = 0.00001


def rotation(g):
    x, y = g[0]
    z = g[1, 1]
    length = sqrt(x + z - 2 * y)
    u, v = (x - y) / length, (z - y) / length
    h = sqrt(x - u * u)
    return u, v, h


@lru_cache(maxsize=5)
def rule(n):
    require(n % 2 == 0 and n >= 256, "Simpson")
    x = np.linspace(-7, 7, n + 1)
    w = np.ones(n + 1)
    w[1:-1:2] = 4
    w[2:-1:2] = 2
    return x, (14 / (3 * n * sqrt(2 * pi))) * w * np.exp(-0.5 * x**2)


def objective(g, lam, n=4096):
    u, v, h = rotation(g)
    z, w = rule(n)
    r = lam[0] * np.exp(u * z - u * u / 2) + lam[1] * np.exp(-v * z - v * v / 2)
    q = h / 2 - np.log(r) / h
    return float(0.05 * sum(lam) + w @ (ndtr(q) - r * ndtr(q - h)))


def other(g, weights):
    # First axis along the first rival. Integrate over the unconditioned residual of the second.
    a, b = weights
    s = sqrt(g[0, 0])
    u = g[0, 1] / s
    v = sqrt(g[1, 1] - u * u)
    stop = s / 2 - log(a) / s

    def f(x):
        p = 1 - a * exp(x * s - 0.5 * s * s)
        if p <= 0:
            return 0.0
        q = b * exp(u * x - 0.5 * u * u)
        t = log(p / q) / v + v / 2
        return (p * ndtr(t) - q * ndtr(t - v)) * exp(-0.5 * x * x) / sqrt(2 * pi)

    return 0.05 * (a + b) + quad(f, -10, stop, epsabs=1e-12, epsrel=1e-12)[0]


def certified(g, lam, pad=GRAM_PAD):
    # A bound on a more informative experiment bounds power on the original one.
    require(g.shape == (2, 2) and np.max(abs(g - g.T)) < 1e-8 and 0 <= pad <= 1, "Gram")
    a = 0.5 * (g + g.T) + pad * np.eye(2)
    u, v, h = rotation(a)
    require(
        min(lam) > 0.001
        and max(lam) < 8
        and len(lam) == 2
        and min(u, v, h) > 0.30
        and max(u, v) < 4
        and u + v < 6
        and h < 6,
        "dual range",
    )
    p = objective(a, lam)
    q = other(a, lam)
    r = other(a[::-1, ::-1], lam[::-1])
    check = max(abs(p - q), abs(p - r))
    require(check < 1e-8, "dual disagreement")
    return dict(
        single=(ndtr(np.sqrt(a.diagonal()) - ndtri(0.95)) + PROB_PAD).tolist(),
        dual=p + PROB_PAD,
        conditioning_error=check,
        rotation=[u, v, h],
        pad=pad,
        weights=list(lam),
    )
