"""Control bound for every old-fit-only test with modern admission, independent availability."""

from math import pi, cosh, exp, sqrt, log
import numpy as np
from .common import require
from .fit_check import Instrument
from .distance import ceiling


def price(k):
    inst = Instrument(k)
    S = inst.old.cov
    T = inst.sep
    residual = S[2:, 2:] - S[2:, :2] @ np.linalg.solve(S[:2, :2], S[:2, 2:])
    sigma = 0.15 * 4.74047 * sqrt(float(np.linalg.eigvalsh(residual)[0]))
    require(sigma > 0.69, "conditional precision")
    sigma = 0.69
    speed = 2 * pi * 4.74047 / sqrt(7996) / sigma
    w = 1.9 * speed**2
    g = 1.15
    factor = (cosh(w) + cosh(g * g * w) - 2 * cosh(g * w)) / (
        2 * (exp(-w / 4) + exp(-g * g * w / 4)) ** 2
    )
    moment = (2 / 3) * (1 - 0.405 / 2)
    symmetric = moment * factor / (1.9**2)
    W = log(1.5)
    freq = log(12004 / 7996) / W
    central = log(11996 / 8004) / W
    edge = (freq - central) * (g - 1) ** 2 * w / 8
    mismatch = 4 * (0.075 * 0.1 * T + 0.001) / (0.998 * 7996 * W)
    require(
        0.2 + 0.123 * T + 0.001 < 4
        and (7996 - 3.5) / (7996 + 3.5) - 0.123 * T / (2 * 7996) > 0.998,
        "window",
    )
    require(2.1 * 1.0e-6 * 28**2 / 2 < 0.001 and 2 * pi * sqrt(2 / 7996) < 0.1, "shift")
    require(
        np.max(abs(inst.old.t)) < 2 and np.min(inst.old.rms) * sqrt(1.76) * 0.15 > 0.54,
        "old scans",
    )
    one = sqrt(freq) * sqrt(36.0) * (2.0e-6 / 0.54) / sqrt(8.0)
    h2 = (sqrt(symmetric + edge + mismatch / 2 + 1.0e-14) + 2 * one) ** 2
    H = 0.8 * h2 / 0.99 + 1.0e-10
    bound = ceiling(H, 800)
    print(k, symmetric, edge, mismatch, H, bound)
    return dict(
        epoch=k,
        span=T,
        sigma_kms=sigma,
        maximum_whitened_square=w,
        h2_at_maximum=factor,
        interior=symmetric,
        boundary=edge,
        mismatch=mismatch,
        curvature_distance=one,
        conditional=H,
        ceiling_800=bound,
    )


def evaluate():
    return dict(values=[price(k) for k in ("long", "short")])
