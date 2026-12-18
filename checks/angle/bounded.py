"""Test milder continuations by exact log-slope envelopes. No bound on the observed prefix slope."""

from math import log
import numpy as np
from scipy.integrate import quad

from common import require
from early import L, BEND, STAR, UNIT, interval, intersection, uniform_margin
from profiles import turn, quadrature
from horizons import piece
from likelihood import certified

# Law, acoustic errors, cap on absolute log slope, fraction of the revised prefix, dual weights.
CASES = (
    ("scaled", "release", 3.0, 0.69, [0.60627, 2.30585]),
    ("scaled", "paper", 3.0, 0.6, [0.55209, 2.32286]),
    ("integrated", "release", 4.0, 0.15, [0.56051, 2.31704]),
    ("integrated", "paper", 4.0, 0.0, [0.50044, 2.33651]),
)
END = 0.5


def extent(m, p, k):
    """Both log envelopes. Break at switches before either quadrature."""
    width = log(BEND / L)
    require(
        0.05 < p < 2 and abs(log(END / p)) < k * width and 1.65 <= k <= 6, "slope range"
    )

    def integral(sign):
        ceiling = 2.0 if sign > 0 else 0.05
        knots = np.clip(
            [
                0.0,
                width,
                (width + sign * log(END / p) / k) / 2,
                sign * log(ceiling / p) / k,
                width - sign * log(ceiling / END) / k,
            ],
            0.0,
            width,
        )
        t = np.unique(knots)
        u, w = quadrature(16)
        main = other = 0.0

        def profile(z):
            v = np.minimum if sign > 0 else np.maximum
            return v(
                ceiling,
                v(p * np.exp(sign * k * z), END * np.exp(sign * k * (width - z))),
            )

        def check(a):
            q = profile(-np.log(a * L))
            return 1 / np.sqrt(0.00009 + m * a + q * a**4)

        for a, b in zip(t[:-1], t[1:], strict=True):
            n = int(np.ceil((b - a) / 0.02))
            z = a + ((1 + u) / 2 + np.arange(n)[:, None]) * (b - a) / n
            x = L * np.exp(z)
            main += (
                0.5
                * (b - a)
                / n
                * np.sum(w * x / np.sqrt(x**3 * (m + 0.00009 * x) + profile(z)))
            )
            other += quad(
                check, np.exp(-b) / L, np.exp(-a) / L, epsabs=1.0e-13, epsrel=1.0e-13
            )[0]
        require(abs(main - other) < 1e-11, "slope integral")
        return main

    return integral(1), integral(-1)


def blend(first, other, w):
    require(0 <= w <= 1, "interpolation")
    pair = {}
    for sign in ("up", "down"):

        def at(key):
            a = np.array(first["pair"][sign][key])
            b = np.array(other["pair"][sign][key])
            return (1 - w) * a + w * b

        pair[sign] = dict(
            m=at("m"), b=at("b"), levels=at("levels").tolist(), sign=sign, v=END, e=END
        )
    return pair


def configuration(sky, cross, proposals, law, metric, cap, weight, lam):
    root = law + "-" + metric
    pair = blend(proposals[root + "-none"], proposals[root + "-local"], weight)
    raw, errors = cross.complete(pair, law, metric, "none", END)
    G, parts, st, target, z, mag, y, d = sky.assemble(
        pair, law, metric, "none", (END, END)
    )
    require(np.max(abs(G - raw)) < 1e-8, "checked signals")
    ranges = []
    cases = [
        (0.30, turn(L)),
        *[(pair[s]["m"], pair[s]["levels"][-1]) for s in ("up", "down")],
    ]
    for state, (m, p) in zip([target, *st], cases, strict=True):
        j0, j1 = extent(m, p, cap)
        limits = interval(
            j0, j1, state.prefix, piece(BEND, STAR, m, END), state.rs / UNIT
        )
        ranges.append((limits - target.t) / sky.sigma)
    shifts = [s.new / sky.sigma for s in [target, *st]]
    lo, hi = intersection(ranges, shifts)
    result = dict(
        k=cap,
        mix=weight,
        origin=target.t,
        ranges=np.array(ranges).tolist(),
        shifts=shifts,
        residual_intersection=[lo, hi],
        errors=errors,
        gram=G.tolist(),
    )
    # Charge 1e-5 standardized units at both ends, and inflate the late Gram.
    if hi - lo > 2e-5:
        late = parts[0] + parts[1]
        rad = uniform_margin(
            np.array(ranges) + [1e-5, -1e-5],
            shifts,
            (late + late.T) / 2 + 0.0001 * np.eye(2),
        )
        result.update(radius=rad, certified=certified(raw, lam))
    return result


def audit(sky, cross, proposals):
    out = {}
    for law, metric, cap, weight, lam in CASES:
        key = law + "-" + metric
        v = configuration(sky, cross, proposals, law, metric, cap, weight, lam)
        require(
            v["radius"] > 0.03
            and (key == "integrated-paper" or v["certified"]["dual"] < 0.8),
            "bounded price",
        )
        first = configuration(sky, cross, proposals, law, metric, 3.0, 0.0, lam)
        require(
            np.diff(first["residual_intersection"])[0] < -2.5, "incompatible old shifts"
        )
        wide = configuration(
            sky,
            cross,
            proposals,
            law,
            metric,
            6.0,
            0.0,
            proposals[key + "-none"]["joint"]["weights"],
        )
        require(wide["radius"] > 1, "all late orientations")
        out[key] = dict(bounded=v, unrefitted=first, wider=wide)
    return out
