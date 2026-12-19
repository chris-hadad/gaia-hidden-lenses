"""Give the two original lists credit for being required simultaneously.

The observational directions and mean bounds are unchanged. The calculation
specializes the neighboring-inequality argument to two one-dimensional lists.
"""

import numpy as np
from scipy.special import ndtr
from common import require
from comparison import covariance_allowance

SKIPS = (
    1,
    2,
    3,
    5,
    7,
    10,
    14,
    19,
    25,
    32,
    40,
    50,
    60,
    75,
    90,
    110,
    135,
    165,
    200,
    245,
    300,
)
SAVINGS = (0.0011, 0.0006)


def terms(c, facet, index):
    rows, plain, q, _, _, _, _, _ = facet
    n = len(plain)
    pos = (2, 3)[index]
    a = rows[:, pos]
    other = rows - rows[0]
    other[:, pos] = 0
    require(
        n == (600, 780)[index] and np.max(abs(other)) < 1e-10, "one varying direction"
    )
    sd = np.sqrt(((rows @ c) * rows).sum(axis=1))
    sv = np.sqrt(q @ c @ q)
    r = rows @ c @ q / (sd * sv)
    v = (rows @ c)[:, pos] / sd
    u = (q @ c)[pos] / sv
    var = c[pos, pos] - (u * u + v * v - 2 * r * u * v) / (1 - r * r)
    require(
        min(sd) > 0.9
        and max(abs(r)) < 0.1
        and min(var) > (4e-6 if index == 0 else 0.15),
        "conditional error",
    )
    return a, plain, np.sqrt(var) * 0.99999, sd, r


def discounts(c, facet, index, width=0.025):
    a, plain, s, sd, r = terms(c, facet, index)
    grid = np.arange(round(4 / width)) * width
    price = np.zeros((len(a), len(grid)))
    for step in SKIPS:
        j = np.arange(step, len(a) - step)
        first = a[j - step] - a[j]
        second = a[j] - a[j + step]
        ok = (first * second > 0) & (abs(first) > 1e-6) & (abs(second) > 1e-6)
        k = j[ok]
        u, v = abs(first[ok]), abs(second[ok])
        rate = 2 * s[k] * u * v / (u + v)
        base = (v * (plain[k] - plain[k - step]) + u * (plain[k] - plain[k + step])) / (
            u + v
        )
        price[k] = np.maximum(price[k], rate[:, None] * grid - base[:, None] - 1e-8)
    price = np.minimum(0.02, price)
    return (price - 5 * price**2) @ (2 * (ndtr(grid + width) - ndtr(grid)))


def complementary(c, facet, index, active):
    # Independent survival integral via the widest possible acceptable interval.
    rows, plain, partner = facet[:3]
    pos = (2, 3)[index]
    i = np.flatnonzero(active)
    v = np.stack(
        (rows[i], np.tile(partner, (len(i), 1)), np.tile(np.eye(5)[pos], (len(i), 1))),
        axis=1,
    )
    gram = (v @ c) @ v.transpose(0, 2, 1)
    sigma = np.sqrt(np.linalg.det(gram) / np.linalg.det(gram[:, :2, :2]))
    require(min(sigma) > (0.002 if not index else 0.38), "conditional variance")
    t = np.arange(1, 1001) * 0.00002
    width = np.full((len(i), len(t)), np.inf)
    for step in SKIPS:
        keep = (i - step >= 0) & (i + step < len(plain))
        j = i[keep]
        u = rows[j - step, pos] - rows[j, pos]
        v = rows[j + step, pos] - rows[j, pos]
        use = (u * v < 0) & (abs(u) > 1e-6) & (abs(v) > 1e-6)
        k = j[use]
        loc = np.flatnonzero(keep)[use]
        d = (t + plain[k, None] - plain[k - step, None]) / abs(u[use, None])
        d += (t + plain[k, None] - plain[k + step, None]) / abs(v[use, None])
        width[loc] = np.minimum(width[loc], d)
    require(np.isfinite(width).all(), "missing neighbors")
    mass = 2 * ndtr(-np.maximum(0.0, width / (2 * sigma[:, None]) + 0.00001))
    return mass @ np.diff(np.r_[0.0, t - 5 * t * t])


def prepare(mod, args, tilt, cross, t):
    h = np.zeros(5)
    h[[0, 4]] = cross
    c = args[0] - t * np.outer(h, h)
    arithmetic = covariance_allowance(args[0], c)
    revised = (c, *args[1:])
    base, facets = mod["corner"].cuts(revised, tilt, True)
    credits = [discounts(c, r, i) for i, r in enumerate(facets)]
    return revised, base, facets, credits, arithmetic


def evaluate(mod, prepared, tilt, caps=SAVINGS, verify=True):
    args, base, facets, credits, arithmetic = prepared
    c, up, down, guards, _, _ = args
    p, q, x, y = base
    a, b, t, d = tilt
    shift = np.linalg.solve([[1.0, a], [b, 1.0]], caps)
    require(min(shift) > 0 and max(caps) < 0.0018, "threshold motion")
    x, y = x - shift[0], y - shift[1]
    sp, sq = np.sqrt(p @ c @ p), np.sqrt(q @ c @ q)
    rho = p @ c @ q / (sp * sq)
    val = mod["corner"].wedge(-x / sp, -y / sq, rho, t * sq / sp, d / sp)[0]
    if verify:
        other = mod["boundary"].integrate(
            -x / sp, -y / sq, rho, t * sq / sp, np.array(d) / sp, n=88
        )[0]
        require(abs(val - other) < 1e-9, "wedge check")
    out = []
    total = 0.0
    for i, (u, x0, y0, facet, idx) in enumerate(
        [(p, x, y, facets[0], [2]), (q, y, x, facets[1], [3])]
    ):
        rows, plain, v, _, w, _, T, D = facet
        active = credits[i] > caps[i] + 0.000003
        target = int(np.argmin(np.linalg.norm(rows - u, axis=1)))
        require(
            active[target] and np.linalg.norm(rows[target] - u) < 1e-8,
            "active reference",
        )
        bound = plain + w * shift[1 - i] - active * caps[i]
        require(abs(bound[target] - x0) < 1e-9, "reference threshold")
        slope = u - rows
        loss = mod["joint"].close_loss
        first = loss(c, u, x0, bound, slope, idx)
        second = loss(c, u + T * v, x0 + T * y0 + D, bound + T * y0 + D, slope, idx)
        W = np.vstack((u + T * v, np.eye(5)[idx]))
        W /= np.sqrt(((W @ c) * W).sum(axis=1))[:, None]
        gram = W @ c @ W.T
        cv = W @ c @ v
        s = v @ c @ v - cv @ np.linalg.solve(gram, cv)
        require(np.min(np.linalg.eigvalsh(gram)) > 0.08 and s > 0.1, "strip")
        total += first + second * min(1.0, 0.399 * D / (T * np.sqrt(s)) + 1e-6)
        rec = dict(
            active=int(np.sum(active)),
            reference=target,
            cap=caps[i],
            minimum=float(min(credits[i][active])),
        )
        if verify:
            check = complementary(c, facet, i, active)
            finer = discounts(c, facet, i, 0.0125)
            _, _, _, sd, r = terms(c, facet, i)
            require(
                min(check) > caps[i] + 0.000001
                and min(finer[active]) > caps[i] + 0.000001
                and min(sd) > 0.97
                and max(abs(r)) < 0.08,
                "credit verification",
            )
            rec.update(
                survival=float(min(check)),
                refined=float(min(finer[active])),
                min_sd=float(min(sd)),
                max_correlation=float(max(abs(r))),
            )
        out.append(rec)
    return dict(
        lower=float(val - total - sum(guards) - 0.00030),
        chance=float(val),
        loss=float(total),
        guards=float(sum(guards)),
        checks=out,
        arithmetic=arithmetic,
    )
