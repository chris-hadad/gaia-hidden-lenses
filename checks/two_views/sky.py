"""Circular viewing geometry with light travel in days and projected positions in au."""

from dataclasses import dataclass
import numpy as np
from camera import EPOCH, YEAR, TAU

W = TAU / YEAR
C = 86400 / 499.004783836
RADIUS = 1.6
LENS = 0.285
BASE = {"earth": (YEAR, 0.0), "k2": (372.5, -52.7), "spitzer": (373.0, -94.4)}
SIGNS = (-1, 1)


def observer(t, instrument, beta=-5.0, *, delay=True, phase=0.0, stretch=1.0):
    """Projected position at reception for a wave arriving at the barycentre at t."""
    period, lag = BASE["earth" if instrument == "scan" else instrument]
    n = TAU / period
    radius = (period / YEAR) ** (2 / 3) * stretch
    if instrument == "scan":
        radius *= 1.01
    a = np.pi / 2 + np.radians(lag + phase) + n * (np.asarray(t) + (EPOCH - 7654.1))
    b = np.radians(beta)
    x = a
    for _ in range(5 if delay else 0):
        x = a - n * radius * np.cos(x) * np.cos(b) / C
    return radius * np.stack([np.sin(x), -np.sin(b) * np.cos(x)], axis=-1)


def basis(t, beta=-5.0):
    """cos and sin of the terrestrial reception phase with the same wave convention."""
    x = np.pi / 2 + W * (np.asarray(t) + (EPOCH - 7654.1))
    a = x
    for _ in range(5):
        x = a - W * np.cos(np.radians(beta)) * np.cos(x) / C
    return np.stack([np.cos(x), np.sin(x)], axis=-1)


def projected(beta):
    return np.array([[0.0, 1.0], [-np.sin(np.radians(beta)), 0.0]])


def line(t, peak, impact, scale, angle):
    a = np.radians(angle)
    v = np.array([np.cos(a), np.sin(a)])
    n = np.array([-v[1], v[0]])
    return (np.asarray(t)[..., None] - peak) / scale * v + impact * n


@dataclass(frozen=True)
class Scene:
    """An Earth path shared by different q. Matrix rows specify the annual sky term."""

    peak: float
    impact: float
    scale: float
    angle: float
    matrix: tuple
    beta: float = -5.0

    def affine(self, t):
        return line(t, self.peak, self.impact, self.scale, self.angle) - (
            np.asarray(self.matrix).reshape(2, 2) @ basis(self.peak, self.beta)
        )

    def earth(self, t):
        return (
            self.affine(t)
            + basis(t, self.beta) @ np.asarray(self.matrix).reshape(2, 2).T
        )

    def position(self, t, instrument, q, **opts):
        return self.earth(t) + q * (
            observer(t, instrument, self.beta, **opts) - observer(t, "earth", self.beta)
        )

    def reflex(self, q):
        return (np.asarray(self.matrix).reshape(2, 2) - q * projected(self.beta)) * (
            RADIUS / (LENS - RADIUS * q)
        )


def family(peak, impact, scale, angle, beta=-5.0, matrix=None):
    m = 0.1 * projected(beta) if matrix is None else np.array(matrix)
    return {
        s: Scene(peak, s * abs(impact), scale, angle, tuple(m.ravel()), beta)
        for s in SIGNS
    }
