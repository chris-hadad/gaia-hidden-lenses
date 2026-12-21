"""Synthetic paired one-dimensional astrometry. Only the two fitted vectors per epoch survive."""

from dataclasses import dataclass
from math import pi, sqrt
import numpy as np
from .common import load, require

D = load("settings")
U = D["U"]
MAS = 1000 / D["distance_pc"]
V = 2 * pi * U
EYE = np.eye(2)


def exposure_times(d):
    return d["start"], d.get("stop", d["start"] + d.get("days", 0) / 365.25)


def visits():
    """Schedules share labels and scans. No actual pointings or dates."""
    rng = np.random.default_rng(D["visits_seed"])

    def draw(n, lo, hi, offset):
        t = np.linspace(lo, hi, n)
        t[1:-1] += rng.uniform(-0.43, 0.43, n - 2) * (hi - lo) / (n - 1)
        a = rng.uniform(0, 2 * pi, n)
        return np.column_stack([t, a, np.arange(n) + offset])

    a, b = exposure_times(D["short"])
    c, d = exposure_times(D["long"])
    n = D["overlap_count"]
    common = draw(n, c, b, 0)
    return {
        "early": draw(D["early"]["count"], *exposure_times(D["early"]), 500),
        "short": np.vstack([draw(D["short"]["count"] - n, a, c - 0.01, 100), common]),
        "long": np.vstack([common, draw(D["long"]["count"] - n, b + 0.03, d, 200)]),
    }


@dataclass
class Window:
    kind: str
    times: np.ndarray
    slits: np.ndarray
    ids: np.ndarray
    x: np.ndarray
    weights: np.ndarray
    normal: np.ndarray
    fit: np.ndarray
    stdev: np.ndarray
    noise: np.ndarray
    noise_ids: list

    @property
    def epoch(self):
        return D[self.kind]["epoch"]

    @property
    def operator(self):
        # [fit coordinate, scan, true sky coordinate]
        return self.fit[:4, :, None] * self.slits[None, :, :]


def window(kind, multiplier=None, scans=None):
    d = D[kind]
    t, a, ids = (visits()[kind] if scans is None else scans).T
    ids = ids.astype(int)
    dt = t - d["epoch"]
    axis = np.column_stack([np.cos(a), np.sin(a)])
    year = 2 * pi * (t - 2000.0)
    p = axis[:, 0] * np.cos(year) + 0.6 * axis[:, 1] * np.sin(year)
    x = np.column_stack([axis, dt[:, None] * axis, p])
    if kind == "long":
        b = D["color_scale"] * (np.sin(2 * a) + 0.3 * np.cos(year * 2 + a))
        x = np.column_stack([x, b])
    sig = d["sigma_mas"] * (1 + 0.18 * np.cos(2 * a + year))
    if multiplier is not None:
        require(
            np.all(np.asarray(multiplier) > 0) and len(multiplier) == len(t), "weights"
        )
        sig = sig / np.sqrt(multiplier)
    weight = 1 / sig**2
    normal = x.T @ (weight[:, None] * x)
    if kind == "long":
        normal[-1, -1] += 1 / D["prior_sd_inverse_um"] ** 2
    fit = np.linalg.solve(normal, x.T * weight)
    require(np.max(np.abs(fit @ x[:, :5] - np.eye(x.shape[1])[:, :5])) < 1e-11, "clock")
    s = sqrt(2 * (1 - D["star_correlation"]))
    raw = fit[:4] * sig * s * d["inflate"]
    if kind == "early":
        noise = np.column_stack(
            [raw, np.eye(4)[:, 2:] * sqrt(2) * D["old_motion_extra_mas_yr"]]
        )
        labels = [("H", i) for i in ids] + [("extra", k) for k in range(2)]
    else:
        r = D["release_correlation"]
        noise = np.column_stack([raw * sqrt(r), raw * sqrt(1 - r)])
        labels = [("shared", i) for i in ids] + [(kind, i) for i in ids]
        if kind == "long":
            # The residual true colour is random. Use the stated prior per star.
            noise = np.column_stack(
                [noise, (fit[:4] @ b) * sqrt(2) * D["prior_sd_inverse_um"]]
            )
            labels += [("colour", 0)]
    # One random differential linear trend for this pair, anchored at J2017.5.
    spin = np.vstack([(d["epoch"] - D["long"]["epoch"]) * EYE, EYE]) * D["frame_mas_yr"]
    noise = np.column_stack([noise, spin])
    labels += [("frame", k) for k in range(2)]
    require(
        noise.shape == (4, len(set(labels))) and len(labels) == len(set(labels)),
        "noise",
    )
    return Window(kind, t, axis, ids, x, weight, normal, fit, sig, noise, labels)


def assemble(windows):
    keys = list(dict.fromkeys(k for w in windows for k in w.noise_ids))
    kmap = {k: i for i, k in enumerate(keys)}
    L = np.zeros((4 * len(windows), len(keys)))
    for i, w in enumerate(windows):
        L[4 * i : 4 * i + 4, [kmap[k] for k in w.noise_ids]] = w.noise
    return L


class Pair:
    def __init__(self, kind, old=None, modern=None):
        require(kind in ("short", "long"), "release")
        self.kind = kind
        self.old = window("early") if old is None else old
        self.new = window(kind) if modern is None else modern
        require(self.old.kind == "early" and self.new.kind == kind, "catalogs")
        self.windows = [self.old, self.new]
        self.epoch = self.new.epoch
        self.span = self.epoch - self.old.epoch
        self.times = np.concatenate([w.times - self.epoch for w in self.windows])
        self.L = assemble(self.windows)
        self.S = self.L @ self.L.T / MAS**2
        self.chol = np.linalg.cholesky(self.S)
        m = len(self.old.times)
        k = np.zeros((8, len(self.times), 2))
        k[:4, :m, :] = self.old.operator
        k[4:, m:, :] = self.new.operator
        self.K = k
        self.poly = [self.apply(self.times**i) for i in range(5)]
        self.motion = np.zeros((6, 8))
        self.motion[:2, :2] = -EYE / self.span
        self.motion[:2, 4:6] = EYE / self.span
        self.motion[2:4, 6:] = EYE
        self.motion[4:, 2:4] = EYE
        self.motion *= U
        self.velocity_cov = self.motion @ self.S @ self.motion.T
        self.axes = np.tile(EYE, (3, 1))
        require(
            np.max(abs(self.motion @ self.poly[1] / U - self.axes)) < 1e-11, "slope"
        )
        require(np.max(abs(self.motion @ self.poly[0])) < 1e-11, "origin")

    def apply(self, f):
        return np.einsum("itj,t->ij", self.K, np.asarray(f))

    def orbit(self, P, e=0.0, phase=0.0):
        """Maps the two projected inner frame vectors to the fits, per unit J."""
        require(P > 5.5 and 0 <= e <= 0.75, "support")
        M = 2 * pi * self.times / P + phase
        E = M.copy()
        if e:
            for _ in range(9):
                E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        require(np.max(abs(E - e * np.sin(E) - M)) < 1e-12, "time")
        f = D["J_span"] / (2 * U * np.sin(pi * D["J_span"] / P))
        return f * np.column_stack(
            [self.apply(np.cos(E) - e), sqrt(1 - e**2) * self.apply(np.sin(E))]
        )


def diagnostic():
    # Measurement design only. No population comparison.
    for k in ("short", "long"):
        p = Pair(k)
        print(
            k, p.span, np.diag(p.S) ** 0.5 * MAS, np.diag(p.velocity_cov) ** 0.5 * 1000
        )
        print("scan intervals", [(w.times.min(), w.times.max()) for w in p.windows])
        print(
            "normal covariance",
            np.max(abs(p.new.fit @ p.new.x[:, :5] - np.eye(p.new.x.shape[1])[:, :5])),
        )
