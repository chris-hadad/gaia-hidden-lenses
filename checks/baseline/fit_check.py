"""An alternative reduction in sky mas and km/s. Only visit definitions are shared."""

from math import sqrt
import numpy as np
from .common import require
from .response import D, visits


class ScanFit:
    def __init__(self, kind, multipliers=None, custom=None):
        d = D[kind]
        year, angle, ids = (visits()[kind] if custom is None else custom).T
        t = year - d["epoch"]
        self.year = year
        self.angles = angle
        self.slits = np.exp(1j * angle)
        self.t = t
        self.id = ids
        self.kind = kind
        self.epoch = d["epoch"]
        j = 2 * np.pi * (year - 2000)
        # Recreate parallax by projecting a unit circular observer.
        self.parallax = ((np.cos(j) + 0.6j * np.sin(j)) * np.conj(self.slits)).real
        self.chromatic = 0.32 * (np.sin(2 * angle) + 0.3 * np.cos(2 * j + angle))
        self.formal = d["sigma_mas"] * (1 + 0.18 * np.cos(2 * angle + j))
        if multipliers is not None:
            self.formal = self.formal / np.sqrt(multipliers)
        self.rms = self.formal * d["inflate"]
        v = np.column_stack(
            (
                self.slits.real,
                self.slits.imag,
                t * self.slits.real,
                t * self.slits.imag,
                self.parallax,
            )
        )
        W = np.diag(1 / self.formal)
        if kind == "long":
            v = np.vstack((np.column_stack((v, self.chromatic)), np.eye(6)[5]))
            W = np.diag(1 / np.r_[self.formal, 0.085])
        self.X = v
        self.A = W @ v
        self.B = np.linalg.lstsq(self.A, W, rcond=None)[0][:4, : len(t)]
        require(np.max(abs(self.B @ v[: len(t), :5] - np.eye(4, 5))) < 1e-12, "fit")
        noise = self.B * self.rms * sqrt(2 - 2 * 0.12)
        self.cov = noise @ noise.T
        if kind == "long":
            y = self.B @ self.chromatic
            self.cov += 2 * 0.085**2 * np.outer(y, y)
        if kind == "early":
            self.cov[2:, 2:] += 2 * 0.20**2 * np.eye(2)
        self.trend = np.vstack([(self.epoch - 2017.5) * np.eye(2), np.eye(2)]) * 0.006

    def read(self, sky):
        return ((sky * np.conj(self.slits)).real) @ self.B.T


class Instrument:
    def __init__(self, kind, old=None, new=None):
        self.old = ScanFit("early") if old is None else old
        self.new = ScanFit(kind) if new is None else new
        self.times = np.r_[self.old.year, self.new.year] - self.new.epoch
        self.sep = self.new.epoch - 1991.25
        common = np.vstack([self.old.trend, self.new.trend])
        self.S = common @ common.T
        self.S[:4, :4] += self.old.cov
        self.S[4:, 4:] += self.new.cov

    def read(self, xy):
        c = len(self.old.t)
        return np.column_stack([self.old.read(xy[:, :c]), self.new.read(xy[:, c:])])


def validate(pair):
    k = pair.kind
    inst = Instrument(k)
    error = np.max(abs(inst.S - pair.S * (1000 / 150) ** 2))
    require(error < 1e-12, "covariance")
    mismatch = 0.0
    for w, v in zip((inst.old, inst.new), pair.windows):
        mismatch = max(mismatch, np.max(abs(w.B - v.fit[:4])))
        require(np.array_equal(w.year, v.times) and mismatch < 1e-12, "design mismatch")
    return dict(max_covariance=float(error), max_fit=float(mismatch))
