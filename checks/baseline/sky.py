"""Compressed synthetic sky fits in AU at the two mission epochs."""

from itertools import product
from math import log, pi, sqrt
import numpy as np
from .common import require
from .response import D, U, MAS, Pair

CLOCKS_INNER = list(product(D["period_yr"], D["inner_e"]))
OPTIONS = [(0, 0, 0)] + [(p, b, v) for p, b in CLOCKS_INNER for v in D["J_kms"]]
A0, A1 = D["a"]
LO, HI = D["annulus"]
BLUR = D["expanded_AU"]
EXT = np.array([LO - BLUR, HI + BLUR])
K = log(EXT[1] / EXT[0]) / log(A1 / A0)
NODES = D["nodes"] * (1 + len(D["e_breaks"]))
STEPS = 16384
TAU = 2 * pi


def corrections(k):
    pair = Pair(k)
    # Bounds outside and inside the importance proposal.
    mu = 4 * pi**2 * 1.15**2 * 1.06
    speed = sqrt(2 * mu / 7990)
    acc = mu / 7990**2
    path = abs(pair.times)
    position = np.linalg.norm(pair.new.operator[:2], axis=(0, 2)).sum()
    err = np.linalg.eigvalsh(pair.S[4:6, 4:6])[-1] ** 0.5
    require(7996 - 28 * speed > 7990 and speed < 0.123 and acc < 1.0e-6, "orbit margin")
    require(max(path) < 28 and np.max(abs(pair.new.times - pair.epoch)) < 2.8, "dates")
    require(position < 2.1 and err < 0.01, "observation margin")
    displacement = position * (1.5 + (mu / 380**2) * 2.8**2 / 2)
    require(displacement < 3.2 and mu / 380**2 < 0.0004, "far position")
    fourth = 24 * mu * 0.123**2 / 7990**4 + 2 * mu * 1e-6 / 7990**3
    wide = fourth * path**4 / 24
    # Third-degree local Lagrange interpolation in the periodic mean anomaly.
    fourth_inner = 24 * (1.1 / 0.9) / 0.9**4 + 2 / 0.9**5
    inn = 1.36 * 4 * (TAU / STEPS) ** 4 / 24 * fourth_inner
    # Independent scan errors within one release pair. Discarding the
    # common trend, H excess and G colour only sharpens this instrument.
    raw_sd = np.r_[tuple(w.stdev * D[w.kind]["inflate"] / MAS for w in pair.windows)]
    raw_sd *= sqrt(2 * (1 - D["star_correlation"]))
    tv = float(np.linalg.norm((wide + inn) / raw_sd) / sqrt(2 * pi))
    require(tv < 2.9e-8, "approximation")
    return dict(
        max_displacement_AU=float(displacement),
        x_sigma_AU=float(err),
        speed_AU_year=speed,
        acceleration_AU_year2=acc,
        fourth_au_year4=fourth,
        wide_AU=float(max(wide)),
        inner_AU=inn,
        tv_per_proposal=tv,
        proposal_mass_factor=K,
    )


def complex_pair(v):
    return np.column_stack([v.real, v.imag])


def eccentric_anomaly(e, rng):
    """Rejection draw at uniform orbital time."""
    n = len(e)
    E = np.empty(n)
    left = np.arange(n)
    while len(left):
        candidate = rng.uniform(-pi, pi, len(left))
        E[left] = candidate
        left = left[1.9 * rng.random(len(left)) > 1 - e[left] * np.cos(candidate)]
    return E


def bank(rng, n):
    projected = EXT[0] * np.exp(rng.random(n) * log(EXT[1] / EXT[0]))
    e = D["max_e"] * np.sqrt(rng.random(n))
    E = eccentric_anomaly(e, rng)
    z = rng.uniform(-1, 1, n)
    axis = np.exp(1j * TAU * rng.random(n))
    spin = TAU * rng.random(n)
    sine = np.sqrt(1 - z * z)
    x = 1 - e * np.cos(E)
    R = projected / sine
    a = R / x
    valid = (a >= A0) & (a <= A1)
    i = D["nodes"] - 1
    index = np.clip(i * np.log(a / A0) / log(A1 / A0), 0, i)
    node = np.floor(index + rng.random(n)).astype(np.int64) + (i + 1) * np.searchsorted(
        D["e_breaks"], e, side="right"
    )
    vr = TAU * e * np.sin(E) / (np.sqrt(a) * x)
    vt = TAU * np.sqrt(1 - e * e) / (np.sqrt(a) * x)
    velo = (vr * sine + vt * (z * np.cos(spin) + 1j * np.sin(spin))) * axis
    fac = -(TAU**2) / R**3
    loc = projected * axis
    acc = loc * fac
    jerk = fac * (velo - 3 * vr * sine * axis)
    poly = np.column_stack([complex_pair(c) for c in (loc, velo, acc / 2, jerk / 6)])
    # Uniform orthogonal frame. Uniform mean anomaly independent of orientation.
    u = rng.uniform(-1, 1, n)
    a1 = np.exp(1j * TAU * rng.random(n))
    phi = TAU * rng.random(n)
    first = np.sqrt(1 - u * u) * a1
    second = (u * np.cos(phi) + 1j * np.sin(phi)) * a1
    frame = np.column_stack([complex_pair(first), complex_pair(second)])
    phase = rng.random(n)
    noise = rng.normal(size=(n, 8))
    require(node.min() >= 0 and node.max() < NODES and np.isfinite(poly).all(), "wide")
    return valid, node, poly, frame, phase, noise


def phase_table(pair, P, b):
    phase = np.arange(STEPS) * TAU / STEPS
    M = phase[:, None] + (TAU / P) * pair.times
    F = M.copy()
    for _ in range(5):
        F -= (F - b * np.sin(F) - M) / (1 - b * np.cos(F))
    require(np.max(abs(F - b * np.sin(F) - M)) < 1e-12, "eccentric phase")
    f = 5.5 / (2 * U * np.sin(5.5 * pi / P))
    return f * np.concatenate(
        [
            np.einsum("nt,itk->nik", q, pair.K, optimize=True)
            for q in (np.cos(F) - b, sqrt(1 - b * b) * np.sin(F))
        ],
        axis=2,
    )


class Sky:
    def __init__(self, kind):
        self.p = Pair(kind)
        self.phase = {(P, b): phase_table(self.p, P, b) for P, b in CLOCKS_INNER if b}
        self.outer = [
            np.column_stack([d**i * self.p.poly[i] for i in range(4)])
            for d in D["clocks"]
        ]
        self.sds = corrections(kind)

    def inner(self, frame, phase, P, b):
        if b == 0:
            c, s = np.cos(TAU * phase[:, None]), np.sin(TAU * phase[:, None])
            u, v = frame[:, :2], frame[:, 2:]
            return np.column_stack([c * u + s * v, c * v - s * u]) @ self.p.orbit(P).T
        labels = phase * STEPS
        j = labels.astype(np.int64)
        h = labels - j
        table = self.phase[P, b]
        out = np.zeros((len(j), 8))
        # Evaluate at h using nodes -1,0,1,2.
        for shift, coeff in (
            (-1, -h * (h - 1) * (h - 2) / 6),
            (0, (h + 1) * (h - 1) * (h - 2) / 2),
            (1, -(h + 1) * h * (h - 2) / 2),
            (2, (h + 1) * h * (h - 1) / 6),
        ):
            out += coeff[:, None] * np.einsum(
                "nij,nj->ni", table[(j + shift) % STEPS], frame
            )
        return out

    def assign(self, marks):
        valid, node, poly, frame, phase, noise = marks
        err = noise @ self.p.chol.T
        wide = tuple(poly @ m.T + err for m in self.outer)
        yield 0, wide
        k = 0
        for P, b in CLOCKS_INNER:
            v = self.inner(frame, phase, P, b)
            for amplitude in D["J_kms"]:
                k += 1
                require(OPTIONS[k] == (P, b, amplitude), "label")
                yield k, tuple(w + amplitude * v for w in wide)
        require(k + 1 == len(OPTIONS), "population")
