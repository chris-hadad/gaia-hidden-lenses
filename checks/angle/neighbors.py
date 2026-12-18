"""Additional protection from neighboring inequalities on the same Gaussian draw."""

import numpy as np
from scipy.special import ndtr

from common import require
from corner import core, reference, tangent, wedge
from joint import close_loss, pdf

TILT = (0.158, 0.048, 1.076, 0.46)
CREDIT = (0.00115, 0.00065)
SKIPS = (
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    10,
    12,
    15,
    18,
    20,
    22,
    25,
    30,
    35,
    40,
    50,
    60,
    75,
    90,
    105,
    120,
    140,
    160,
    185,
    210,
    250,
    300,
)


def shortening(C, rows, bound, partner, index, axes, credit, step=0.025):
    # A row can be relaxed only when all its required neighbors give a verified saving.
    width = 600 if index == 0 else 780
    size = len(rows)
    require(size == width * (1 if index == 0 else 5), "blocks")
    ids = np.arange(size)
    active = (
        (ids >= 130) & (ids < 501)
        if index == 0
        else ((ids % width >= 105) & (ids % width < 275))
    )
    pos = 2 if index == 0 else 3
    a = rows[:, pos]
    # The exact definition is the shared basis within each block, before arithmetic.
    z = np.zeros_like(rows)
    z[:, pos] = 1.0
    if index:
        z[:, 1] = np.repeat(axes, width)
    for j in range(0, size, width):
        cuts = rows[j : j + width] - rows[j]
        require(
            abs(cuts - (a[j : j + width] - a[j])[:, None] * z[j]).max() < 1e-9,
            "one direction",
        )
    sd = np.sqrt(((rows @ C) * rows).sum(axis=1))
    sv = np.sqrt(partner @ C @ partner)
    r = rows @ C @ partner / (sd * sv)
    h = z @ C
    first = (h * rows).sum(axis=1) / sd
    other = h @ partner / sv
    var = (h * z).sum(axis=1) - (first**2 + other**2 - 2 * r * first * other) / (
        1 - r**2
    )
    require(
        min(sd) > 0.9
        and max(abs(r)) < 0.1
        and min(var) > (4.0e-6 if not index else 0.15),
        "conditional scale",
    )
    lower = np.sqrt(var) * 0.99999
    normal = np.arange(round(4 / step)) * step
    loss = np.zeros((size, len(normal)))
    for gap in SKIPS:
        # Two inequalities on opposite sides in slope. Orientation need not follow position.
        i = ids[active & (ids % width >= gap) & (ids % width < width - gap)]
        plus = a[i - gap] - a[i]
        minus = a[i] - a[i + gap]
        ok = (abs(plus) > 1e-6) & (abs(minus) > 1e-6) & (plus * minus > 0.0)
        j = i[ok]
        b, c = abs(plus[ok]), abs(minus[ok])
        rate = 2 * lower[j] * b * c / (b + c)
        start = ((bound[j] - bound[j - gap]) * c + (bound[j] - bound[j + gap]) * b) / (
            b + c
        )
        loss[j] = np.maximum(loss[j], rate[:, None] * normal - start[:, None] - 1.0e-8)
    # Half-normal bins. Ignore the upper tail. T - 5*T^2 is increasing here.
    mass = 2 * (ndtr(normal + step) - ndtr(normal))
    t = np.minimum(loss, 0.02)
    saving = (t - 5 * t**2) @ mass
    require(min(saving[active]) > credit + 1e-6, "insufficient neighbor saving")
    return active * credit, dict(
        count=int(active.sum()),
        min_saving=float(min(saving[active])),
        min_conditional=float(min(lower)),
        min_sd=float(min(sd)),
        max_r=float(max(abs(r))),
        credit=credit,
    )


def chord(step):
    x = np.linspace(-8.0, 8.0, round(16 / step) + 1)
    masses = np.diff(ndtr(x))
    first = -np.diff(pdf(x))
    right = (first - x[:-1] * masses) / step
    wt = np.r_[masses - right, 0] + np.r_[0, right]
    require(min(wt) > -1.0e-11, "chord roundoff")
    return x, np.maximum(wt, 0.0)


def two_dimensional(intercept, loading, refinement=1):
    # Tensor of upper chords for both convex functions, M and M^2.
    z, u = chord(0.10 / refinement)
    t, v = chord(0.04 / refinement)
    rotation = np.linalg.svd(loading, full_matrices=False)[-1]
    require(np.max(abs(rotation @ rotation.T - np.eye(2))) < 1e-12, "rotation")
    a = loading @ rotation.T
    bank = intercept[:, None] + a[:, 0, None] * t
    peak = np.empty((len(z), len(t)))
    for i, x in enumerate(z):
        peak[i] = np.maximum(0.0, np.max(bank + a[:, 1, None] * x, axis=0))
    require(max(abs(intercept)) < 2.0 and np.max(abs(a)) < 1.0, "chord tails")
    return u @ peak @ v + 1e-9, u @ (peak**2) @ v + 1e-9


def loss(C, base, rhs, threshold, slope, idx, refinement=1):
    if len(idx) == 1:
        return close_loss(C, base, rhs, threshold, slope, idx)
    cov = C[np.ix_(idx, idx)]
    cv = (C @ base)[idx]
    sd = np.sqrt(base @ C @ base)
    cond = sd**2 - cv @ np.linalg.solve(cov, cv)
    require(cond > 0.3, "thin strip variance")
    loading = slope[:, idx]
    center = threshold - rhs
    rest = cov - np.outer(cv, cv) / sd**2
    mean = cv * rhs / sd**2
    one = two_dimensional(
        center + loading @ mean, loading @ np.linalg.cholesky(rest), refinement
    )[0]
    two = two_dimensional(center, loading @ np.linalg.cholesky(cov), refinement)[1]
    return pdf(rhs / sd) / sd * one + 0.1211 * two / cond + 1.0e-7


def price(args, axes, tilt=TILT, savings=CREDIT, refinement=1, details=False):
    C, up, down, guards, shift, info = args
    require(shift == 0, "single target")
    a, b, t, h = tilt
    k = 1 - a * b
    R = reference(C, up, down)
    initial, base, corr = core(C, R, tilt)
    P, Q, cp, cq = base
    delta = np.linalg.solve([[1.0, a], [b, 1.0]], savings)
    require(min(delta) > 0.0, "paired lowering")
    x0, y0 = cp - delta[0], cq - delta[1]
    sp, sq = np.sqrt(P @ C @ P), np.sqrt(Q @ C @ Q)
    chance = wedge(-x0 / sp, -y0 / sq, corr, t * sq / sp, h / sp)[0]
    summary = []
    facets = []
    for i, (ref, p, q, x, y, w, T, D, idx) in enumerate(
        (
            (R[0], P, Q, x0, y0, a, t, h, [2]),
            (R[1], Q, P, y0, x0, b, 1 / t, h / t, [1, 3]),
        )
    ):
        rows = k * ref[2] - w * q
        sd = np.sqrt(((rows @ C) * rows).sum(axis=1))
        den = np.sqrt(q @ C @ q)
        r = rows @ C @ q / (sd * den)
        g = tangent(w * den / sd, r, T * den / sd, D / sd)
        plain = k * ref[3] + sd * g - w * (y + delta[1 - i])
        rebate, check = shortening(
            C, rows, plain, q, i, axes, savings[i], 0.025 / refinement
        )
        target = np.argmax(ref[3] / np.sqrt(((ref[2] @ C) * ref[2]).sum(axis=1)))
        require(
            rebate[target] == savings[i]
            and abs(plain[target] + w * delta[1 - i] - rebate[target] - x) < 1e-10,
            "reference participates",
        )
        bound = plain + w * delta[1 - i] - rebate
        slope = p - rows
        require(abs(np.delete(slope, idx, axis=1)).max() < 1e-10, "varying coordinates")
        A = loss(C, p, x, bound, slope, idx, refinement)
        B = loss(C, p + T * q, x + T * y + D, bound + T * y + D, slope, idx, refinement)
        W = np.vstack([p + T * q, np.eye(5)[idx]])
        W = W / np.sqrt(np.sum((W @ C) * W, axis=1))[:, None]
        gram = W @ C @ W.T
        cv = W @ C @ q
        sd2 = q @ C @ q - cv @ np.linalg.solve(gram, cv)
        require(
            np.min(np.linalg.eigvalsh(gram)) > 0.06 and sd2 > 0.10,
            "partner conditioning",
        )
        strip = min(1.0, 0.399 * D / (T * np.sqrt(sd2)) + 1e-6)
        summary.append(
            dict(**check, reference=int(target), strip=strip, losses=[A, B * strip])
        )
        facets.append((rows, bound, q, y, w, ref[3], T, D, rebate, plain))
    lower = chance - sum(sum(r["losses"]) for r in summary) - sum(guards) - 0.00010
    if details:
        return (P, Q, x0, y0), facets
    return dict(
        initial=initial,
        base=chance,
        tilt=list(tilt),
        slack_charge=0.00010,
        discounts=summary,
        shift=delta.tolist(),
        guards=guards,
        lower=lower,
    )
