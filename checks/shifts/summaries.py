"""Only functions of retained measurements. Censored velocity coordinates stay absent."""

import numpy as np
from math import sqrt
from .orbits import U, V
from .common import require


def dot(x, y):
    return x.real * y.real + x.imag * y.imag


def angle3(x, length):
    return (x > 0.5 * length).astype(int) + (x > sqrt(0.75) * length)


def direction(x, length):
    # Finer near parallel and near perpendicular to the separation.
    return sum((x > f * length).astype(int) for f in (0.20, 0.5, 0.75, 0.90, 0.975))


def code(x, scale, step, last):
    return np.minimum((abs(x) * scale / step).astype(int), last)


def first(w):
    v = np.where(w.clean, w.early, 0.0)
    r = abs(w.X)
    base = code(v, np.sqrt(r) / V, 0.1, 14)
    return np.where(w.clean, 3 * base + angle3(abs(dot(v, w.X)), abs(v) * r), 45)


class Motion:
    """A fixed-period linear estimate of the potential contaminating chord.

    The estimate may be quite wrong. Both its mistakes and the correlations
    among terms are included by evaluating this same function on every law.
    """

    def __init__(self, w, later=False):
        self.scale = np.sqrt(abs(w.X)) / V
        self.axis = w.X / abs(w.X)
        a, b, c = w.pos[:3]
        self.Y = y = U * (c - a) / 12
        self.B = B = b - (a + c) * 0.5
        d = y + 2.07392685 * B - np.where(w.clean, w.early, 0.0)
        r = w.X - a + 3 * y / U + 1.15838444 * B
        if later:
            f = w.pos[3] - 2 * c + b + 1.618033989 * B
            j = np.where(
                w.clean,
                1.45940409 * r + 0.30410022 * d - 1.35690164 * f,
                1.88169982 * r - 1.45946538 * f,
            )
            err = np.where(w.clean, 0.037, 0.03993)
            leak = np.where(w.clean, -1.197, -1.50045)
        else:
            j = np.where(w.clean, 3.41866754 * r + 1.22289718 * d, 6.39128331 * r)
            err = np.where(w.clean, 0.101884, 0.122903)
            leak = np.where(w.clean, 7.6359, 9.534)
        self.err = err
        self.j = j
        s2 = 1.5 * 0.0075**2
        self.strength = abs(B) ** 2 / s2 + abs(j - leak * B) ** 2 / (
            err**2 - s2 * leak**2
        )
        self.bmag = abs(B)


def kin(m):
    j = m.j
    # Shrink the correction when the measured change is comparable to its noise.
    weight = np.clip((abs(j) / m.err - 1.3) / 3.3, 0, 1)
    bend = np.clip((m.bmag / 0.0091856 - 2) / 7, 0, 1)
    fall = 1.0 - 0.33 * np.clip((abs(j) - 0.24) / 0.5, 0.0, 1.0)
    factor = fall * np.maximum(0.94 * weight, 0.65 * bend)
    corrected = m.Y - factor * j
    x = m.scale
    raw = abs(m.Y)
    parallel = abs(dot(m.Y, m.axis))
    a = 6 * code(raw, x, 0.04, 39) + direction(parallel, raw)
    b = 3 * code(raw, x, 0.08, 19) + angle3(parallel, raw)
    u = abs(corrected)
    angle = angle3(abs(dot(corrected, m.axis)), u)
    alignment = abs(dot(corrected, m.B)) > 0.7071 * u * m.bmag
    v = 6 * code(u, x, 0.08, 19) + 2 * angle + alignment
    return a, b, v


def motion(m, indices, drift=None):
    # 240 low, 2 x 60 intermediate and 3 x 120 high = 720.
    a, b, v = indices
    h = 0.0 if drift is None else abs(drift)
    strength = m.strength + (h / 0.0424264) ** 2
    medium = 240 + 60 * (h > 0.10) + b
    g = (m.strength > 100).astype(int) + (m.strength > 400)
    if drift is not None:
        g = np.where((h > 0.28) & (m.strength < 100), 2, g)
    return np.where(
        strength < 13.0, a, np.where(strength < 42.0, medium, 360 + 120 * g + v)
    )


def absolute(m, mean, drift):
    # Calibrated-control score, 240 low and 2 x 60 curved = 360.
    z = -12 * drift / (8 * U)
    r = np.sqrt(abs(m.Y) ** 2 + mean**2)
    a = abs(dot(m.Y, m.axis))
    base = 6 * code(r, m.scale, 0.04, 39) + direction(a, r)
    v = abs(dot(m.Y, m.B) + z * mean) / np.maximum(1.0e-15, np.hypot(m.bmag, z))
    s = m.strength + (drift / 0.0424264) ** 2
    return np.where(
        s < 13.0,
        base,
        240 + 60 * (s >= 100) + 3 * code(v, m.scale, 0.06, 19) + angle3(a, r),
    )


def packs(record, radial, components):
    """One label per method. Input 'radial' includes measurement errors."""
    main = Motion(record)
    v = kin(main)
    later = Motion(record, True)
    result = dict(
        early=first(record), sky=motion(main, v), late=motion(later, kin(later))
    )
    for name, add in components.items():
        x, y = radial + add
        drift = y - x
        result[name] = motion(main, v, drift)
        if name in ("centroid", "dim", "twin"):
            result["ref-" + name] = absolute(main, (x + y) * 0.5, drift)
    return result


def verify(bins, dims):
    require(bins.keys() == dims.keys(), "missing summaries")
    for k, label in bins.items():
        require(
            np.issubdtype(label.dtype, np.integer)
            and label.min() >= 0
            and label.max() < dims[k],
            "cell limits " + k,
        )
