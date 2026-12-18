"""The three-coordinate law and admissible extension intervals. No data or scores on import."""

from fractions import Fraction
import numpy as np
from common import require

# HTML, Lodha et al. (2026), Eq. 19. Rows are 100 theta*, baryons, baryons + cold.
HTML = (
    ("44.434", "4.1749", "-79.866"),
    ("4.1749", "9.8960", "-42.219"),
    ("-79.866", "-42.219", "1221.7"),
)
# PDF p.10, Eq. 19, read from bottom right. Rows are bc, b, 100 theta*.
PDF = (
    ("1221.7", "-42.219", "-79.866"),
    ("-42.219", "9.8960", "4.1749"),
    ("-79.866", "4.1749", "44.434"),
)

L = 3.4
BEND = 11.0
CAP = 2.0
DRAG = 1061.0
STAR = 1091.0
UNIT = 299792.458 / 70
RADIATION = 0.00009
TARGET_B = 0.02244


def covariance(first=HTML, second=PDF):
    a = np.array([[Fraction(v) / 10**9 for v in row] for row in first])
    b = np.array([[Fraction(v) / 10**9 for v in row] for row in second])
    require(
        a.shape == b.shape == (3, 3)
        and np.array_equal(a, a.T)
        and np.array_equal(a, b[::-1, ::-1]),
        "transcription",
    )
    m, n, t = b[0]
    s, f = b[1, 1:]
    h = b[2, 2]
    det = m * s - n * n
    require(m > 0 and det > 0, "density minors")
    v = (s * t - n * f) / det
    w = (m * f - n * t) / det
    d = h - v * t - w * f
    require(d > 0, "angle complement")
    return np.asarray(b, float), np.array([float(v), float(w)]), float(d)


def limits(p, end, sign, cap=CAP):
    """Plateau interval on (L,BEND) for a tail constant from BEND. Infinity is a limit."""
    require(np.isfinite([p, end, cap]).all() and p > 0 and 0 < end <= cap, "endpoint")
    if sign == "local":
        return 0.0, np.inf
    require(
        (sign == "up" and p <= end) or (sign == "down" and p >= end),
        "incompatible continuation",
    )
    return min(p, end), max(p, end)


def interval(lo, hi, prefix, tail, horizon):
    """Range of 100 times the angle in radians. Use common length units throughout."""
    require(
        np.isfinite([lo, hi, prefix, tail, horizon]).all()
        and 0 <= lo <= hi
        and min(prefix, tail, horizon) > 0,
        "integral interval",
    )
    return np.array([100 * horizon / (prefix + tail + v) for v in (hi, lo)])


def intersection(ranges, shifts):
    """All intervals translated back to the same target, first row the target itself."""
    x = np.array(ranges, dtype=float)
    d = np.array(shifts, dtype=float)
    require(
        x.ndim == 2
        and x.shape[1] == 2
        and len(x) >= 2
        and d.shape == (len(x),)
        and d[0] == 0
        and np.all(np.isfinite(x))
        and np.all(np.isfinite(d))
        and np.all(x[:, 0] <= x[:, 1]),
        "translated intervals",
    )
    y = x - d[:, None]
    return np.array([y[:, 0].max(), y[:, 1].min()])


def uniform_margin(ranges, shifts, late_gram):
    """Max cross-correlation radius leaving an intersection for every direction.

    Use the Gram of the two whitened late shifts only (no densities).
    Interval and shift units must be conditional angular standard deviations.
    The result is before imposing the external restriction R < 1.
    """
    x = np.array(ranges, float)
    overlap = intersection(x, shifts)
    require(overlap[0] <= overlap[1], "no match")
    y = x - np.asarray(shifts)[:, None]
    g = np.asarray(late_gram, float)
    require(
        len(x) == 3
        and g.shape == (2, 2)
        and np.all(np.isfinite(g))
        and np.array_equal(g, g.T)
        and np.min(g.diagonal()) >= 0
        and Fraction(g[0, 0]) * Fraction(g[1, 1]) >= Fraction(g[0, 1]) ** 2,
        "Gram",
    )
    g = np.pad(g, ((1, 0), (1, 0)))
    best = np.inf
    for i in range(3):
        for j in range(3):
            dist = Fraction(g[i, i]) + Fraction(g[j, j]) - 2 * Fraction(g[i, j])
            if dist:
                best = min(best, (y[j, 1] - y[i, 0]) / np.sqrt(float(dist)))
    return best
