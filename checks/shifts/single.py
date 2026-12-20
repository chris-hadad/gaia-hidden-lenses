"""One position after the first survey."""

import numpy as np
from . import summaries as s
from .orbits import U, V


def folded(v, axis, scale, b=None, err=None):
    t = abs(v)
    a = abs(s.dot(v, axis))
    low = 6 * s.code(t, scale, 0.04, 39) + s.direction(a, t)
    if b is None:
        return low
    angle = abs(s.dot(v, b)) > 0.70710678 * t * abs(b)
    high = 6 * s.code(t, scale, 0.08, 19) + 2 * s.angle3(a, t) + angle
    return np.where(abs(b) < 2.7 * err, low, 240 + 120 * (abs(b) >= 6 * err) + high)


def index(record):
    r = abs(record.X)
    axis = record.X / r
    scale = np.sqrt(r) / V
    z = record.pos[2]
    velocity = U * (z - record.X) / 15.0
    dev = np.where(record.clean, velocity - record.early, 0.0)
    solo = folded(velocity, axis, scale, dev, 0.045)
    solo = np.where(
        record.clean,
        solo,
        360
        + 3 * s.code(velocity, scale, 0.08, 19)
        + s.angle3(abs(s.dot(velocity, axis)), abs(velocity)),
    )
    return solo
