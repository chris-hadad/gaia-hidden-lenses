"""Independent synthetic distance profiles, deterministic error envelopes and checks."""

import math
import numpy as np
from scipy.linalg import norm
from common import require
from tails import SD, power

MAG = 5 / math.log(10)


def envelope(z, h, w, width, curvature, bias=0.0, rounded=False):
    """Maximal interpolation error plus an optional independent rounding allowance."""
    require(
        curvature >= 0 and bias >= 0 and width > 0 and min(w) >= 0 and max(w) <= width,
        "envelope",
    )
    v = 0.5 * curvature * w * (width - w) * 1e-10 + bias
    if rounded:
        d = 0.000005
        require(min(z) > d and 1 + min(h) > d, "rounding domain")
        v += d * (8 + MAG * (1 / (z - d) + 1 / (1 + h - d)))
    return v


def profile_costs(p, z, h, w, width):
    aa = np.abs(p)
    priced = {}
    for curv, base, rounded in (
        (20, 0, False),
        (20, 0, True),
        (20, 0.001, True),
        (20, 0.003, True),
        (20, 0.01, True),
        (80, 0, True),
    ):
        v = envelope(z, h, w, width, curv, base, rounded)
        # Sum of absolute products and a separate row-sum bound.
        val = float(v @ aa @ v)
        require(val <= 1136 * float(v @ v) + 1e-9, "absolute row sum")
        tag = f"curve{curv}_bias{int(base * 1000)}_rounded{int(rounded)}"
        priced[tag] = dict(
            energy_upper=float(math.ceil((val * 1.0000001 + 0.000001) * 10000) / 10000),
            row_sum_upper=float(1136 * (v @ v)),
        )
    return priced


def profile_laws(p, z, h, r, rank, b, w, width):
    v = np.asarray(z, float)
    u = np.asarray(h, float)
    require(
        np.min(v) > 0.0005 and np.max(v) <= 2.4 and np.min(u) > -0.05,
        "redshift coverage",
    )
    # Displacements relative to log[z(1+h)]. No empirical distances.
    profiles = {
        "coasting": MAG * np.log(np.log1p(v) / v),
        "matter": MAG * np.log(2 / (np.sqrt(1 + v) * (1 + np.sqrt(1 + v)))),
        "quadratic": 0.6 * (v / 2.4) ** 2,
        "wrong_frame": MAG * (np.log1p(u) - np.log1p(v)),
        "step": 0.08 * (v < 0.10),
        "undulation": 0.08 * np.sin(2 * math.pi * v / 0.04),
        "alias_stress": 0.03 * np.cos(np.arange(len(v)) * math.sqrt(2)),
    }
    results = {}
    for name, y in profiles.items():
        q = float(y @ r @ y)
        m = float(norm(b @ y) ** 2)
        require(abs(q - m) < 1e-8 * (1 + m) and q >= -1e-8, "profile check")
        energy = max(m, q, 0.0)
        results[name] = dict(energy=energy, power=[power(rank, s, energy) for s in SD])
    costs = profile_costs(p, v, u, w, width)
    for val in costs.values():
        val["power"] = [power(rank, s, val["energy_upper"]) for s in SD]
    require(
        max(results[z]["energy"] for z in ("coasting", "matter", "quadratic"))
        <= costs["curve20_bias0_rounded0"]["energy_upper"],
        "analytic examples",
    )
    return dict(examples=results, costs=costs)


def tie_cost(p, z, h, r):
    v = np.asarray(z, float)
    u = np.asarray(h, float)
    # Correct tie centering uses the known prefactor. The redshift-only baseline cancels.
    d = MAG * np.log1p(u)
    e = MAG * (np.log1p(u) - np.log1p(v))
    discrepancy = float(e @ r @ e)
    # Check the same functional by retaining every row of the heliocentric term.
    require(abs(float(d @ r @ d) - discrepancy) < 1e-6, "heliocentric factor")
    err = 0.000005 * (8 + MAG * (1 / (v - 0.000005) + 1 / (1 + u - 0.000005)))
    active = np.diag(r) > 0.0
    ignored = ~active
    require(not np.any(r[ignored]), "absent cycles")
    d = err * active
    return dict(
        omitted_prefactor_energy=discrepancy,
        rounding_upper=0.000001 + 1.0000001 * float(d @ np.abs(p) @ d),
        rows=int(sum(active)),
    )


def published(p, c, x, b):
    """Separate the producer's profiled residual and its marginalization constant."""
    n = len(p)
    a = np.ones(n)
    t = float(a @ p @ a)
    y = np.sin(np.arange(n) * math.sqrt(17)) * 0.012
    full = float(y @ p @ y)
    shared = float(a @ p @ y)
    q = full - shared**2 / t
    direct = float((y - shared / t) @ p @ (y - shared / t))
    remove = b @ y
    # A change of variance multiplies the quadratic and moves the additive constant.
    logterm = math.log(t / (2 * math.pi))
    cost = float(remove @ remove)
    require(t > 0 and 0 <= cost <= q + 1e-9 and abs(q - direct) < 1e-9, "nested fit")
    for s in SD:
        w = p / s**2
        u = float(a @ w @ a)
        check = float(y @ w @ y - (a @ w @ y) ** 2 / u + math.log(u / (2 * math.pi)))
        require(
            abs(q / s**2 + logterm - 2 * math.log(s) - check) < 1e-8, "marginal shift"
        )
    require(
        np.max(abs(b @ x)) < 1e-6 and np.max(abs(b @ c @ b.T - np.eye(len(b)))) < 1e-7,
        "orthogonal split",
    )
    return dict(
        variance_constant=logterm,
        profiled_rank=n - 1,
        removed_by_curve=n - 1 - len(b),
        synthetic_single_level=q,
        synthetic_curve=cost,
        normalization_shift=[-2 * math.log(s) for s in SD],
    )
