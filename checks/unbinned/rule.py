"""Whole-family lower bounds for calibrated designs. Proposals stored only as spline coefficients."""

from decimal import Decimal as D
import numpy as np
from scipy.special import ndtr
from common import require
from experiment3 import grid, coupling
from profiles import Curve, DENSITY, B
from profiles import comparisons
from reference import bao

GUARD = 1.644854


def response_vectors(z):
    # Evaluate the one-dimensional relaxed histories in blocks. No interpolation of means.
    curve = Curve(z, order=12)
    values = np.arange(520, 1001, dtype=float) / 1000
    acoustic, sn = comparisons(curve, values)
    return curve, values, acoustic, sn


def polynomial(z, coeff):
    # Evaluate the intended decimal polynomial before binary rounding.
    nodes = grid()
    breaks = [(a + b) / 2 for a, b in zip(nodes[:-2], nodes[1:-1])]
    c = list(map(lambda v: D(str(v)), coeff))
    require(len(c) in (23, 24) and max(map(abs, c)) < D("1e9"), "coefficients")

    def f(u):
        x = min(u, nodes[-1])
        v = c[0] + c[1] * x + c[2] * x * x
        v += sum(
            a * max(D(0), x - t) ** 2 for a, t in zip(c[3:23], breaks, strict=True)
        )
        if len(c) == 24 and u <= D(".1"):
            v += c[-1]
        return float(v)

    return np.array(list(map(f, z)))


def score(p, mask, z, row):
    d = polynomial(z, row["coeff"])
    require((len(row["coeff"]) == 24) == (row["form"] == "plus"), "step term")
    # Reconstruct the complete precision action on the retained coordinates.
    # Keep the residual on omitted rows to bound error, never probe their means.
    y = np.zeros((len(mask), 2))
    y[mask, 0] = d
    y[mask, 1] = 1
    if not mask.all():
        y[~mask] = np.linalg.solve(
            p[np.ix_(~mask, ~mask)], -p[np.ix_(~mask, mask)] @ y[mask]
        )
    b = p @ y
    offset = -b[mask, 0].sum() / b[mask, 1].sum()
    y = y[:, 0] + offset * y[:, 1]
    b = p @ y
    s = b[mask]
    # Exact direction is P_m d, centered in the marginal metric.
    # Recenter the input on the retained coordinates to bound its numerical error.
    m = max(abs(d).max(), abs(offset), abs(y).max())
    require(m < 1.0 and np.linalg.norm(p, ord=np.inf) < 1200, "bound inputs")
    # Per-row forward error from the raw product. Include initial rounding on retained inputs.
    rowerr = 1.0e-12 * (np.abs(p) @ np.abs(y)) + 3.0e-12 * m
    err = np.linalg.norm(rowerr[mask])
    if not mask.all():
        err += 100 * (np.linalg.norm(b[~mask]) + np.linalg.norm(rowerr[~mask]))
    # Exact recentering: P_m 1 / (1'P_m 1) has 2-norm at most sqrt(1200/denom).
    e = np.ones(len(mask))
    if not mask.all():
        e[~mask] = np.linalg.solve(
            p[np.ix_(~mask, ~mask)], -p[np.ix_(~mask, mask)].sum(axis=1)
        )
    v = p @ e
    den = v[mask].sum()
    require(
        np.max(abs(e)) < 100 and np.linalg.norm(v[~mask]) < 1e-6 and den > 1000,
        "offset",
    )
    err += (abs(s.sum()) + 1e-9 + np.sqrt(len(s)) * err) * np.sqrt(1200 / (den - 1))
    bound = err * np.sqrt(len(s))
    require(bound < 0.00015 and np.sum(abs(s)) < 500, "precision action")
    return s, d, bound


def verify_direction(z, s, bound):
    # After the pivot, weight by 1/(A-.0013). Enforce every suffix inequality.
    i = np.argsort(z)
    labels, idx = np.unique(z[i], return_index=True)
    w = np.add.reduceat(s[i], idx)
    first = labels <= 0.2
    early = np.cumsum(w[first])
    A = 0.28 * (1 + labels) ** 3 + 0.00009 * (1 + labels) ** 4 - 0.0013
    late = -np.cumsum((w / A)[~first][::-1])
    lower = min(early.min(), late.min() * A[~first].min())
    require(lower > bound + 1e-8, "unproved sign")
    require(abs(w.sum()) < 1e-8, "centering")
    return lower


def margins(
    spec, ref, p, mask, z, metric="release", rho=0.0, shared=False, verify=True
):
    t, U, ac, sn = ref
    s, d, bound = score(p, mask, z, spec)
    w = np.array(spec["acoustic"])
    wm = spec["matter"]
    eps = spec["eps"]
    random = spec["noise"]
    tau = spec["tau"]
    require(
        len(w) == 13 and np.max(w) <= 0 and -500 < wm < 0 and min(w) > -50,
        "auxiliary signs",
    )
    low = t.z <= 0.10
    signfloor = verify_direction(t.z, s, bound) if verify else 0
    Bmat = np.array(bao.covariance(metric, True), float)
    step = abs(s @ low)
    noise = s @ d
    errvar = abs(d).max() * bound + 1e-8
    vS = noise + errvar + ((step + bound) * random) ** 2
    L = ac @ (-w)
    require(np.min(L) > 0, "negative BAO")
    # Lower support for P=-w.BAO-wm*(m-.3)-wb*(b-B), varying the ruler if specified.
    if shared:
        wb = -w @ t.T * 0.13 / B
        vP = w @ Bmat @ w + np.array([wm, wb]) @ DENSITY @ np.array([wm, wb])
        # Restrict the baryon interval with two separate guards, see proof.
        values = []
        for b in [0.02184, 0.02304]:
            C = L * np.sqrt(0.28) * (0.30) ** (-0.23) * (b / B) ** 0.13
            m = np.clip((-0.27 * C / wm) ** (1 / 1.27), 0.28, 0.31)
            values.append(C * m ** (-0.27) - wm * (m - 0.30) - wb * (b - B))
        P = w @ t.T + np.minimum(*values)
        extra = 2 * ndtr(GUARD - 0.00060 / np.sqrt(DENSITY[1, 1]))
    else:
        wb = 0.0
        vP = w @ Bmat @ w + (wm * tau) ** 2
        m = np.clip((np.sqrt(0.28) * L / (-2 * wm)) ** (2 / 3), 0.28, 0.31)
        P = w @ t.T + np.sqrt(0.28 / m) * L - wm * (m - 0.30)
        extra = 0.0
    require(0 < vP < 10 and 0 < vS < 10, "variance")
    vP += 1e-8
    P -= 1e-6
    require(np.max(abs(sn)) < 2.0 and np.isfinite(sn).all(), "integral ratios")
    S = sn @ s + 2 * eps * (step + bound) + 2 * bound + 1e-6
    cross = 0.0
    if rho == "arbitrary":
        # All positive semidefinite completions. Other calibration independent.
        cross = np.sqrt((w @ Bmat @ w) * vS)
    elif rho:
        require(mask.all(), "covariance scope")
        v = coupling(z)
        cross = (
            rho
            * w[0]
            * np.sqrt(Bmat[0, 0])
            * (v @ d)
            / np.sqrt(v @ np.linalg.solve(p, v))
        )
    var = vS + vP + 2 * cross + 1e-6
    require(var > 0, "joint variance")
    # Within [l,r] use monotonicity alone, no numerical derivative or in-cell fit.
    intervals = (P[1:] - S[:-1]) / np.sqrt(var)
    left = np.arange(0, 155)
    right = np.arange(210, len(U))
    left_margin = np.minimum.accumulate(intervals[:190][::-1])[::-1][left]
    right_margin = np.minimum.accumulate(intervals[190:])[right - 191]
    core = np.minimum(left_margin[:, None], right_margin[None, :])
    lfail = ndtr(GUARD - P[left] / np.sqrt(vP))
    rfail = ndtr(GUARD + S[right] / np.sqrt(vS))
    power = ndtr(core - GUARD) - lfail[:, None] - rfail[None, :] - extra - 1e-7
    i, j = np.unravel_index(np.argmax(power), power.shape)
    require(P[left[i]] > 0 and S[right[j]] < 0 and core[i, j] > 0, "tail coverage")
    adaptive = None
    if not rho:
        # S is convex in the pivot. Lower P by the chord allowance from all BAO terms.
        mult = np.diff(S) / np.diff(P)
        require(0 < mult.min() and mult.max() < 6, "positive slope")
        loss = 1.1 * 0.75 * L[:-1] * 1e-6 / (8 * (0.28 + U[:-1]) ** 2)
        upper = (
            np.maximum(S[:-1] - mult * P[:-1], S[1:] - mult * P[1:])
            + mult * loss
            + 1e-6
        )
        slopes = np.r_[mult, 0.0]
        cut = np.r_[upper, S[-1]] + GUARD * np.sqrt(vS + vP * slopes**2)
        # Condition on the auxiliary standard normal. Each affine threshold is
        # monotone. The larger endpoint on each interval suffices.
        agrid = np.arange(-8000, 8001) / 1000
        require(vP > 0.01, "auxiliary conditioning")
        endpoint = np.maximum(agrid[1:] * np.sqrt(vP), agrid[1:] * np.sqrt(vP - 2e-8))
        mx = np.max(cut[:, None] + slopes[:, None] * endpoint, axis=0)
        # Envelope argument is the negative of the auxiliary observation.
        # Both variance upper and lower are checked in the signed probability.
        err = 2 * errvar + 4 * (step + 1) * bound * random**2 + 1e-6
        require(vS > err, "variance error")
        standardized = np.where(mx <= 0, mx / np.sqrt(vS), mx / np.sqrt(vS - err))
        chance = ndtr(-standardized - 1e-6) @ np.diff(ndtr(agrid))
        adaptive = float(chance - ndtr(GUARD - P[0] / np.sqrt(vP)) - extra - 1e-6)
    return dict(
        adaptive=adaptive,
        lower=float(power[i, j]),
        u=[U[left[i]], U[right[j]]],
        base=core[i, j],
        S=S[right[j]],
        P=P[left[i]],
        sds=[np.sqrt(vS), np.sqrt(vP), np.sqrt(var)],
        fail=[lfail[i], rfail[j], extra],
        step=step,
        rounding=bound,
        min_sign=signfloor,
        wb=wb,
        rho=rho,
        shared=shared,
        metric=metric,
    )
