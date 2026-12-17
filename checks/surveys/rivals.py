"""Evaluate a two-rival upper bound at specified nonnegative multipliers."""

import numpy as np
from scipy.special import ndtr
from common import require


def dual_geometry(gram):
    x, y = gram[0]
    z = gram[1, 1]
    length = np.sqrt(x + z - 2 * y)
    u, v = (x - y) / length, (z - y) / length
    h = np.sqrt(x - u * u)
    return u, v, h


def dual(gram, weights, n=4096):
    u, v, h = dual_geometry(gram)
    require(0 < u < 4 and 0 < v < 4 and u + v < 6 and h > 0.3, "dual range")
    a, b = weights
    require(a > 0 and b > 0 and n >= 512 and n % 2 == 0, "multipliers")
    z = np.linspace(-7, 7, n + 1)
    g = a * np.exp(u * z - u * u / 2) + b * np.exp(-v * z - v * v / 2)
    t = h / 2 - np.log(g) / h
    w = np.ones(n + 1)
    w[1:-1:2] = 4
    w[2:-1:2] = 2
    f = (ndtr(t) - g * ndtr(t - h)) * np.exp(-z * z / 2) / np.sqrt(2 * np.pi)
    return 0.05 * (a + b) + (14 / n) / 3 * (w @ f)
