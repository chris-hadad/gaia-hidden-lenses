"""Independent full-log-a parent. Cartesian orbital elements and individual component fluxes."""

from math import pi
import numpy as np
from .common import require
from .common import data as load

U = 4.74047
V = 2 * pi * U


def prior():
    lock = load("choices")
    hidden = np.asarray(lock["hidden"])
    require(
        hidden.shape == (2, 84, 8)
        and lock["denominator"] == 100000
        and hidden.min() >= 0
        and hidden.sum(axis=-1).max() <= 50000,
        "populations",
    )
    return (
        np.concatenate([(100000 - hidden.sum(axis=2))[:, :, None], hidden], axis=2)
        / 100000
    )


def frame(a):
    # Uniform unit quaternion, as the direction of a 4D normal.
    w, x, y, z = a / np.linalg.norm(a, axis=0)
    p = np.array([1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)])
    q = np.array([2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)])
    return p, q


def kepler(m, e):
    # Fixed independent solver with a residual check at each propagated date.
    E = m + 0.82 * e * np.sign(np.sin(m))
    for _ in range(11):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    require(np.max(abs(E - m - e * np.sin(E))) < 2.0e-13, "orbital residual")
    return np.cos(E), np.sin(E)


def sky(q):
    return q[0] + 1j * q[1]


def single(a, e, m, p, q, omega, t):
    c, s = kepler(m + omega * t, e)
    j = np.sqrt(1 - e * e)
    return a * (p * (c - e) + q * (j * s)), U * a * omega * (
        j * c * q[2] - s * p[2]
    ) / (1 - e * c)


def mass_ratio(J, P, bright):
    coeff = J / (U * np.cbrt(0.6 * P**2) * 2 * np.sinc(5.5 / P) * pi / P)
    # Use primary flux fraction minus primary mass fraction.
    a = np.where(bright, 0.70, 0.0)
    b = np.where(bright, 1.0, 0.45)
    for _ in range(51):
        x = 0.5 * (a + b)
        val = 1 / (1 + x**4) - 1 / (1 + x)
        left = (val < coeff) != bright
        a = np.where(left, x, a)
        b = np.where(left, b, x)
    x = np.where(J > 0.0, (a + b) / 2, 0.0)
    require(
        np.max(abs(1 / (1 + x**4) - 1 / (1 + x) - coeff)) < 2.0e-14, "mass inversion"
    )
    return x


def peak(v, q, sigma=2.25, line_power=3.0, offset=0.15):
    # Independently bracket on the more strongly absorbing side using log odds.
    area = np.where(q == 0, 1.0, q) ** line_power
    f = q / (1 + q)
    gap = offset - v
    K = (gap / sigma) ** 2 * 0.25
    lo = np.zeros_like(v)
    hi = lo + 0.5
    for _ in range(44):
        c = 0.5 * (lo + hi)
        lower = np.log(c) - np.log1p(-c) < np.log(area) + (2 * c - 1) * K
        lo = np.where(lower, c, lo)
        hi = np.where(lower, hi, c)
    return np.where(q > 0, f * v + gap * (lo + hi) / 2, 0.0)


def population(n, rng, slope=1.0, umax=0.9, shape=2.0):
    # The initial phase and a unconditional on any eligibility criterion.
    t, e0, phase = rng.random((3, n))
    if slope == 1:
        a = np.exp((1 - t) * np.log(3800.0) + t * np.log(125000.0))
    else:
        a = ((1 - t) * 3800.0 ** (1 - slope) + t * 125000.0 ** (1 - slope)) ** (
            1 / (1 - slope)
        )
    e = umax * e0 ** (1.0 / shape)
    p, q = frame(rng.normal(size=(4, n)))
    mean = phase * 2 * pi
    pos, _ = single(a, e, mean, p, q, 0.0, 0.0)
    radius = abs(sky(pos))
    # Check before excluding any misses: all displacements (also in stresses)
    # are within one relative inner separation plus 0.02 AU.
    possible = (radius > 7950) & (radius < 12050)
    size = int(possible.sum())
    require(size > 0, "empty bound")
    uu = rng.random((9, size))
    i, j = frame(rng.normal(size=(4, size)))
    r = rng.normal(size=(21, size))
    return dict(
        a=a[possible],
        e=e[possible],
        phase=mean[possible],
        p=p[:, possible],
        q=q[:, possible],
        inner_axes=(i, j),
        u=uu,
        noise=r,
        parent=n,
        wide_prefilter=size,
    )


def readings(
    batch,
    law,
    arm,
    *,
    mass=1.0,
    coplanar=False,
    inner_e=0.0,
    period=None,
    brightness=None,
    noise=0.0075,
    occupancy="strict",
    zero=0.0,
    elapsed=0.0,
    calibration=0.0,
    slope_bias=0.0,
    velocity_bias=0.0,
    line="blend",
    weight=3.0,
    sigma=2.25,
    offset=0.15,
    completion=0.8,
    preferential=False,
    forced_amplitude=None,
):
    a, e, t = batch["a"], batch["e"], batch["phase"]
    p, q = batch["p"], batch["q"]
    u, g = batch["u"], batch["noise"]
    n = len(a)
    knot = 20 * np.log(a / 3800) / np.log(125000 / 3800)
    ii = np.minimum(19, np.floor(knot).astype(int))
    rem = knot - ii
    lo = ii + 21 * ((e >= 0.45).astype(int) + (e >= 0.7) + (e >= 0.82))
    choices = (1 - rem[:, None]) * law[arm, lo] + rem[:, None] * law[arm, lo + 1]
    typ = np.sum(np.cumsum(choices, axis=1)[:, :-1] < u[0, :, None], axis=1)
    if occupancy == "single":
        typ = np.zeros(n, int)
    elif occupancy == "random":
        typ = 8 * (u[0] < 0.19)
    elif occupancy != "strict":
        raise ValueError("incidence")
    hidden = typ != 0
    J = np.array([0.0, 0.08, 0.14, 0.20, 0.26, 0.32, 0.38, 0.44, 0.50])[typ]
    if forced_amplitude is not None:
        J = hidden * forced_amplitude
    P = 40 + 40 * u[1] if period is None else np.full(n, period)
    bright = u[2] < 0.5 if brightness is None else np.full(n, brightness, dtype=bool)
    ratio = mass_ratio(J, P, bright)
    primary = ratio / (1 + ratio)
    i, j = (p, q) if coplanar else batch["inner_axes"]
    ae = np.cbrt(0.6 * P**2)
    require(
        np.min(a * (1 - e) / ae) > 7.2
        and np.max(ae * (1 + inner_e)) < 49
        and np.min(ae * (1 - inner_e)) > 1.0,
        "hierarchy",
    )
    freq = (1.0 + 0.15 * arm) * np.sqrt(4 * pi * pi * mass / a**3)

    def at(y):
        big, w = single(a, e, t, p, q, freq, y)
        small, v = single(ae, inner_e, u[3] * 2 * pi, i, j, 2 * pi / P, y)
        first = sky(big) + primary * sky(small)
        second = sky(big) + (primary - 1) * sky(small)
        light = (first + ratio**4 * second) / (1 + ratio**4)
        return light, w, v, abs(sky(small))

    position, _, _, res0 = at(0.0)
    x = position + 0.02 * np.sqrt(u[4]) * np.exp(2j * pi * u[5])
    before, _, _, res1 = at(-2.75)
    after, _, _, res2 = at(2.75)
    err = (0.045 * (g[0] + 1j * g[1]) + velocity_bias * x / abs(x)) * 2.75 / U
    before -= err
    after += err
    v0 = (after - before) * U / 5.5
    eligible = (abs(x) >= 8000.0) & (abs(x) <= 12000.0)
    imaged = hidden & (np.maximum.reduce([res0, res1, res2]) >= 18.0)
    bent = abs(x - (before + after) * 0.5) > 0.10
    veto = imaged | bent
    clean = (abs(v0) <= 1.5 * V / np.sqrt(abs(x))) & (~veto)

    z = []
    rv = []
    for l0, y in enumerate((3.0, 9.0, 15.0, 21.0)):
        light, base, v, _ = at(y)
        z.append(
            light
            + noise * (g[2 + l0] + 1j * g[6 + l0])
            + slope_bias * y * x / abs(x) / U
        )
        if y not in (3.0, 15.0):
            continue
        if line == "blend":
            added = peak(v, ratio, sigma, weight, offset)
        elif line == "primary":
            added = primary * v
        elif line == "centroid":
            added = (primary * v + (primary - 1) * v * ratio**4) / (1 + ratio**4)
        else:
            raise ValueError("unknown spectroscopic response")
        total = base + added + zero * g[13] + calibration
        rv.append(
            total + 0.030 * g[10 + len(rv)] + (elapsed * g[12] if y == 15.0 else 0.0)
        )

    def take(a):
        return np.asarray(a)[..., eligible]

    complete = u[6] < completion
    if preferential:
        # Same mean .80 if high speeds have measure one half. Keep the actual outcome.
        fast = abs((z[2] - z[0]) * U / 12) * np.sqrt(abs(x)) / V > 0.65
        complete = u[6] < np.where(fast, 1.0, 0.60)
    return dict(
        X=take(x),
        vel=take(np.where(clean, v0, np.nan + 1j * np.nan)),
        release=take(clean),
        imaged=take(imaged),
        bent=take(bent),
        count=take(veto),
        hidden=take(hidden),
        sky=take(z),
        rv=take(rv),
        complete=take(complete),
        noise=take(g[14]),
        fwd=take(u[7]),
        scalar=take(velocity_bias + g[15]),
        n=n,
    )


def records(batches, law, arm, **args):
    rows = [readings(b, law, arm, **args) for b in batches]
    out = {
        k: np.concatenate([a[k] for a in rows], axis=-1) for k in rows[0] if k != "n"
    }
    out["n"] = sum(row["n"] for row in rows)
    require(out["n"] == sum(b["wide_prefilter"] for b in batches), "prefilter")
    out["parents"] = sum(b["parent"] for b in batches)
    return out
