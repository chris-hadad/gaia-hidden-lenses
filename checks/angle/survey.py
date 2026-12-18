"""Recheck the whole late design. Only anonymous aggregate diagnostics leave this module."""

from decimal import Decimal
from itertools import combinations
from collections import Counter
import numpy as np

from algebra import (
    basis,
    covariance,
    metric_bounds,
    check_rank,
    marginal,
    two_ways,
    edges,
    components,
    Residual,
)
from readers import masks, rounded_masks, first_eligible
from common import require
from reference import a, bao


def units(p, x, d):
    # Millimagnitudes. All offsets remain free. Scale both axes of the precision.
    original = Residual(p, x).gram(d)
    converted = Residual(p / 1000**2, x).gram(1000 * d)
    wrong = Residual(p / 1000, x).gram(1000 * d)
    err = np.max(abs(converted - original))
    require(
        err < 1e-8 * (1 + np.max(abs(original)))
        and np.max(abs(wrong - original)) > 1e-4,
        "unit conversion",
    )
    return float(err)


def validate_inputs(projection):
    ids, g, z, hel, p = projection
    n = len(z)
    require(n == len(ids) == len(g) == len(hel) == 2884 and p.shape == (n, n), "shape")
    require(np.isfinite(p).all() and np.array_equal(p, p.T), "symmetric precision")
    c = covariance(p)
    bounds = metric_bounds(p, c)
    require(
        bounds["refined_floor"] > 0.1225
        and bounds["norm"] < 1136
        and bounds["inverse_residual"] < 2e-8,
        "conditioning",
    )
    residual = np.linalg.norm(c @ p - np.eye(n), ord=np.inf)
    require(residual < 1e-9, "reverse product")
    require(
        all(
            Decimal(0) < u <= Decimal("2.4") and abs(u - v) < Decimal(".05")
            for u, v in zip(z, hel, strict=True)
        ),
        "redshift support",
    )
    frames = sum(x != y for x, y in zip(z, hel, strict=True))
    require(frames == 2879, "frame count")
    groups = {}
    for j, t in enumerate(ids):
        groups.setdefault(t, []).append(j)
    pairs = [ab for group in groups.values() for ab in combinations(group, 2)]
    require(
        Counter(map(len, groups.values())) == {1: 2631, 2: 82, 3: 27, 4: 2}
        and len(pairs) == 175
        and all(z[j] == z[k] and hel[j] == hel[k] and g[j] != g[k] for j, k in pairs),
        "repeat keys",
    )

    def linked(shift):
        j, k = (np.array(pairs).T + shift) % n
        return int(np.sum(c[j, k] > 0.20 * np.sqrt(c[j, j] * c[k, k])))

    require((linked(0), linked(1)) == (124, 26), "noise orientation")
    use = masks(z)
    for shifts in rounded_masks(z).values():
        require(all(np.array_equal(shifts[k], v) for k, v in use.items()), "endpoints")
    use["first"] = first_eligible(ids, use["all"])
    expected = {
        "all": (2884, 2742, 2647, 20, 11, 2643),
        "near": (2566, 2515, 2440, 20, 8, 2435),
        "middle": (2197, 2197, 2144, 8, 0, 2139),
        "low": (2788, 2646, 2551, 18, 11, 2549),
        "first": (2742, 2742, 2647, 20, 0, 2642),
    }
    info = {}
    for key, keep in use.items():
        sub = c[np.ix_(keep, keep)]
        r = marginal(p, keep)
        err = float(np.linalg.norm(sub @ r - np.eye(len(r)), ord=np.inf))
        wrong = float(np.linalg.norm(r - p[np.ix_(keep, keep)], ord=np.inf))
        require(err < 1e-8 and (key != "middle" or wrong > 247), "marginal inverse")
        x = basis(g[keep])
        count = x.shape[1]
        t = ids[keep]
        zz = np.asarray(z, dtype=object)[keep]
        _, j, k = edges(t)
        rank = count - len(set(components(x, j, k)))
        check_rank(x[j] - x[k], rank)
        count_z = len(set(zz))
        _, jz, kz = edges(zz)
        shape = count_z - len(set(components(x, jz, kz)))
        actual = (len(t), len(set(t)), count_z, count, rank, shape)
        require(
            actual == expected[key]
            and len(set(t) & set(ids[~keep])) == (111 if key == "first" else 0),
            "incidence or membership",
        )
        check_rank(x, count)
        info[key] = dict(counts=actual, inverse=err, wrong=wrong)
    x = basis(g)
    t = np.asarray(z, float)
    d = np.column_stack((0.01 * t, 0.01 * np.cos(17 * t), 0.01 * np.sin(np.arange(n))))
    check = two_ways(p, c, x, d)
    check["millimag_error"] = units(p, x, d)
    require(np.max(abs(x.T @ Residual(p, x).apply(d)[0])) < 1e-7, "offset invariance")
    for name in ("release", "paper"):
        q = np.array(bao.covariance(name, True), float)
        require(
            q.shape == (13, 13)
            and np.min(np.linalg.eigvalsh(q)) > 0.001
            and np.count_nonzero(q) == 25
            and q[-2, -2] < 0.532**2,
            "late errors",
        )
    return dict(
        n=n,
        frames=frames,
        pairs=len(pairs),
        above=linked(0),
        rotated=linked(1),
        precision=bounds,
        reverse=residual,
        cuts=info,
        contrasts=check,
        moments=a.moments(),
        distance_needed=a.normal_check(),
    )
