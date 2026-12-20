"""Synthetic wide orbits and the retained relative measurements, in AU and km/s."""

from math import pi, log
from dataclasses import dataclass
import numpy as np
from .common import require
from .common import data as load
from .profiles import inverse, peak

D = load("settings")
U = D["U_kms"]
V = 2 * pi * U
LO, HI = D["annulus"]
A0, A1 = D["a"]
MARGIN = D["margin"]
WIDTH = log((HI + MARGIN) / (LO - MARGIN))
NODES = (D["log_intervals"] + 1) * (len(D["e_edges"]) - 1)
AMP = np.array(D["J"])
KINDS = ("centroid", "low", "high", "dim", "twin")


@dataclass
class Record:
    X: np.ndarray
    early: np.ndarray  # nan on a censored velocity
    clean: np.ndarray  # True on a reported velocity
    pos: np.ndarray  # 3, 9, 15, optional 21

    def __post_init__(self):
        require(
            len(self.pos) == 4
            and self.X.shape
            == self.early.shape
            == self.clean.shape
            == self.pos[0].shape,
            "record shape",
        )
        require(
            np.array_equal(np.isfinite(self.early), self.clean), "missing velocities"
        )


def anomaly(rng, n):
    e = 0.90 * np.sqrt(rng.random(n))
    E = np.empty(n)
    todo = np.arange(n)
    while len(todo):
        x = rng.uniform(-pi, pi, len(todo))
        E[todo] = x
        todo = todo[1.90 * rng.random(len(todo)) > 1 - e[todo] * np.cos(x)]
    return e, E


def wide(e, E, a, z, phi, clock, t):
    """Increments relative to the original projected radius, signed perspective."""
    x = 1 - e * np.cos(E)
    j = np.sqrt(1 - e * e)
    s = np.sqrt(1 - z * z)
    er = (np.cos(E) - e) / x
    et = j * np.sin(E) / x
    tx = z * np.cos(phi) + 1j * np.sin(phi)
    tz = -s * np.cos(phi)
    p = er * s - et * tx
    q = et * s + er * tx
    pz = er * z - et * tz
    qz = et * z + er * tz
    rate = 2 * pi * clock / (a * np.sqrt(a))

    def solve(year, line=False):
        m = rate * year
        h = m / x
        for _ in range(3):
            h -= (h - 2 * e * np.cos(E + h / 2) * np.sin(h / 2) - m) / (
                1 - e * np.cos(E + h)
            )
        require(
            np.max(abs(h - 2 * e * np.cos(E + h / 2) * np.sin(h / 2) - m)) < 3.0e-15,
            "wide time",
        )
        step = (
            2 * a * np.sin(h / 2) * (-np.sin(E + h / 2) * p + j * np.cos(E + h / 2) * q)
        )
        if not line:
            return step
        u = E + h
        rv = a * U * rate * (-np.sin(u) * pz + j * np.cos(u) * qz) / (1 - e * np.cos(u))
        return step, rv

    first, last = solve(-2.75), solve(2.75)
    x3, r3 = solve(3, True)
    x15, r15 = solve(15, True)
    return (
        (last - first) * U / 5.5,
        (first + last) * 0.5,
        np.array([x3, solve(9), x15, solve(21)]) + t,
        np.array([r3, r15]),
    )


def inner(rng, n, period=None):
    P = rng.uniform(40, 80, n) if period is None else np.broadcast_to(period, (n,))
    phase = rng.uniform(-pi, pi, n)
    cos = rng.uniform(-1, 1, n)
    rot = np.exp(2j * pi * rng.random(n))
    s = np.sqrt(1 - cos * cos)
    radius = rot * s
    tangent = rot * (cos * np.cos(phase) + 1j * np.sin(phase))
    tz = -s * np.cos(phase)
    rate = 2 * pi / P
    a = np.cbrt(0.6 * P * P)

    def pos(t):
        return np.cos((t - 9) * rate) * radius + np.sin((t - 9) * rate) * tangent

    def velocity(t):
        return (
            U * rate * a * (-np.sin((t - 9) * rate) * cos + np.cos((t - 9) * rate) * tz)
        )

    early = pos(0)
    require((a < 18).all(), "resolution")
    arm = 5.5 / (2 * U * np.sin(2.75 * rate))
    return dict(
        P=P,
        a=a,
        arm=arm,
        offset=arm * early,
        vel0=np.sin(9 * rate) * radius + np.cos(9 * rate) * tangent,
        veto=arm * early * (1 - np.cos(2.75 * rate)),
        late=arm * np.array([pos(t) for t in (3, 9, 15, 21)]),
        line=np.array([velocity(3), velocity(15)]),
    )


def lines(params, J, which=KINDS):
    """Additions to the wide radial velocity at both endpoints. No b_i is inferred."""
    if J == 0:
        return {k: np.zeros_like(params["line"]) for k in which}
    k = params["arm"] * J / params["a"]
    v = params["line"]
    ans = {}
    if "centroid" in which:
        ans["centroid"] = k * v
    for t, base, blend in [(False, "low", "dim"), (True, "high", "twin")]:
        if base in which or blend in which:
            q = inverse(k, t)
            if base in which:
                ans[base] = v * (q / (1 + q))
            if blend in which:
                ans[blend] = peak(
                    v,
                    q,
                    D["primary_width_kms"],
                    D["absorption_power"],
                    D["secondary_shift_kms"],
                )
    return ans


def propose(rng, n, clocks=(1.0, 1.15), period=None):
    t = (LO - MARGIN) * np.exp(WIDTH * rng.random(n))
    e, E = anomaly(rng, n)
    z = rng.uniform(-1, 1, n)
    phi = rng.uniform(-pi, pi, n)
    a = t / ((1 - e * np.cos(E)) * np.sqrt(1 - z * z))
    valid = (a >= A0) & (a <= A1)
    # Preserve the original rejection probability when masking an out-of-range orbit.
    i = D["log_intervals"]
    f = np.clip(i * np.log(a / A0) / log(A1 / A0), 0, i)
    node = np.floor(f + rng.random(n)).astype(int) + (i + 1) * np.searchsorted(
        D["e_edges"][1:-1], e, side="right"
    )
    k = inner(rng, n, period)
    center = 0.02 * np.sqrt(rng.random(n)) * np.exp(2j * pi * rng.random(n))

    def coord(shape):
        return rng.normal(size=shape) + 1j * rng.normal(size=shape)

    noise0 = D["velocity_kms"] * coord(n)
    positions = D["sky_AU"] * coord((4, n))
    rv = D["line_kms"] * rng.normal(size=(2, n))
    # Set a at invalid positions to avoid extreme omitted sky scales. They never enter the bank.
    a = np.where(valid, a, A1)
    models = []
    for d in clocks:
        vel, bow, pos, radial = wide(e, E, a, z, phi, d, t)
        models.append((vel + noise0, bow, pos + positions, radial + rv))
    return dict(
        node=node,
        t=t,
        e=e,
        a=a,
        valid=valid,
        center=center,
        k=k,
        models=models,
        rotation=np.exp(2j * pi * rng.random(n)),
    )


def observe(o, J):
    k = o["k"]
    delta = o["center"] + J * k["offset"]
    X = o["t"] + delta
    r = abs(X)
    use = o["valid"] & (r >= LO) & (r <= HI)
    records = []
    rot = o["rotation"]
    for vel, bow, pos, radial in o["models"]:
        discrepancy = abs(o["center"] + k["veto"] * J - bow)
        require(
            np.all(~use | (discrepancy <= D["veto_AU"])), "unexpected curvature veto"
        )
        v0 = vel + J * k["vel0"]
        keep = abs(v0) <= D["cut"] * V / np.sqrt(r)
        record = Record(
            X * rot,
            np.where(keep, v0 * rot, np.nan + 1j * np.nan),
            keep,
            (pos + J * k["late"]) * rot,
        )
        records.append((record, radial))
    return use, records
