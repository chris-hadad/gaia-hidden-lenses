"""Check the harder decision with different normal conditioning and a margin grid."""

import numpy as np
from scipy.special import ndtr
from boundary import integrate
from common import require
from neighbors import SKIPS, price
from rules import standardize
from sharpened import prepare


def width_bound(C, rows, threshold, q, axes, index, credit):
    # Compute widths at a proposed margin rather than thresholds at a normal draw.
    size = (600, 780)[index]
    loc = (2, 3)[index]
    i = np.flatnonzero(credit > 0.0)
    z = np.zeros((len(i), 5))
    z[:, loc] = 1.0
    if index:
        z[:, 1] = np.array(axes)[i // size]
    # Direct 3 by 3 Gram determinant for the remaining standard deviation.
    projection = np.stack([rows[i], np.tile(q, (len(i), 1)), z], axis=1)
    g = (projection @ C) @ projection.transpose(0, 2, 1)
    sig = np.sqrt(np.linalg.det(g) / np.linalg.det(g[:, :2, :2]))
    require(min(sig) > (0.39 if index else 0.002), "nondegenerate nuisance")
    t = np.r_[np.arange(1, 401) * 0.00001, np.arange(81, 401) * 0.00005]
    width = np.full((len(i), len(t)), np.inf)
    for step in SKIPS:
        # Same cell on the falling side. Use both directions in either slope order.
        pick = (i % size >= step) & (i % size + step < size)
        base = i[pick]
        a, b = (
            rows[base - step, loc] - rows[base, loc],
            rows[base + step, loc] - rows[base, loc],
        )
        has = (a * b < 0) & (abs(a) > 1.0e-6) & (abs(b) > 1.0e-6)
        j = base[has]
        locs = np.flatnonzero(pick)[has]
        for node in (j - step, j + step):
            actual = rows[node] - rows[j]
            require(
                np.max(np.abs(actual - actual[:, loc, None] * z[locs]), initial=0.0)
                < 1e-10,
                "slope isolation",
            )
        left = (t + threshold[j, None] - threshold[j - step, None]) / abs(a[has, None])
        right = (t + threshold[j, None] - threshold[j + step, None]) / abs(b[has, None])
        width[locs] = np.minimum(width[locs], left + right)
    require(np.isfinite(width).all(), "no neighbors")
    scaled = np.maximum(0.0, width / (2 * sig[:, None]) + 0.00001)
    # Right endpoint lower sum of the decreasing survival function, against d(t-5 t^2).
    value = 2 * ndtr(-scaled) @ np.diff(np.r_[0.0, t - 5 * t**2])
    require(min(value - credit[i]) > 1.0e-6, "independent credit")
    return dict(tested=len(i), min_credit=min(value), min_sigma=min(sig), bins=len(t))


def contact(C, facet):
    # Maximize the undiscounted wedge by conditioning and bisection, then check
    # its tangent majorant numerically. The x-coordinate is the moved boundary.
    rows, c, q, y, w, sup, scale, hit, discount, plain = facet
    k = 1 - 0.158 * 0.048
    sd = np.sqrt(((rows @ C) * rows).sum(axis=1))
    sv = np.sqrt(q @ C @ q)
    rho = rows @ C @ q / (sd * sv)
    b = (k * sup - c - w * y - discount) / sd
    rate = w * sv / sd
    t = scale * sv / sd
    h = hit / sd
    require(min(rate) > 0.04 and min(sd) > 0.9 and max(abs(rho)) < 0.04, "resolution")

    def test(z, n=48):
        return integrate(b - rate * z, z, rho, t, h, rate, n)

    lo, hi = np.full(len(rows), -1.5), np.full(len(rows), 3.0)
    require(np.min(test(lo)[1]) > 0 and np.max(test(hi)[1]) < 0, "bracket")
    for _ in range(33):
        mid = (hi + lo) / 2
        left = test(mid)[1] > 0
        lo = np.where(left, mid, lo)
        hi = np.where(left, hi, mid)
    y0 = (lo + hi) / 2
    peak, res = test(y0, 80)
    check = np.max(abs(test(lo)[0] - peak))
    require(
        check < 1e-9
        and max(peak) < 0.0499993
        and min(peak) > 0.0499985
        and np.max(abs(res)) < 1.0e-9,
        "active probability",
    )

    # Independent x-partial by finite differences, on nominal unrelaxed contacts.
    def shifted(v):
        return integrate(b - rate * y0 + v, y0, rho, t, h, rate, 80)[0]

    dx = (shifted(0.00001) - shifted(-0.00001)) / 0.00002
    slope = dx / peak
    require(min(dx) > 0.02 and max(slope / (2 * sd)) < 5.0, "log tangent")
    return dict(
        count=len(rows),
        unadjusted_peak=max(peak),
        residual=max(abs(res)),
        direct_error=check,
        min_partial=min(dx),
        max_log_factor=max(slope / (2 * sd)),
        min_tilt=min(rate),
        max_correlation=max(abs((1 + t * rho) / np.sqrt(1 + 2 * rho * t + t * t))),
    )


def direct(args, meta, certificate, base, facets):
    C = args[0]
    p, q, x, y = base
    t, h = certificate["tilt"][2:]
    sp, sq = np.sqrt(p @ C @ p), np.sqrt(q @ C @ q)
    v = integrate(
        -x / sp, -y / sq, p @ C @ q / (sp * sq), t * sq / sp, np.array(h) / sp, n=88
    )[0]
    require(abs(v - certificate["base"]) < 1.0e-10, "tight base")
    out = []
    for i, facet in enumerate(facets):
        rows, threshold, partner, _, _, _, _, _, rebates, plain = facet
        alt = width_bound(
            C, rows, plain, partner, meta["auxiliary_loading"], i, rebates
        )
        out.append(dict(**contact(C, facet), **alt))
    return dict(probability=v, checks=out)


def run(workspace, case, params, refinement=False, auditor=None):
    args, terms, meta = prepare(workspace, case, params)
    axes = meta["auxiliary_loading"]
    res = price(args, axes)
    base, facets = price(args, axes, details=True)
    validation = direct(args, meta, res, base, facets)
    ev = np.linalg.eigvalsh(standardize(args[0]))
    require(ev[0] > 0.3 and ev[-1] < 1.9 and res["lower"] > 0.80007, "tight threshold")
    result = dict(
        rule=res,
        measure=meta,
        direct=validation,
        covariance=args[0].tolist(),
        eigen=[min(ev), max(ev)],
    )
    if refinement:
        second = price(args, axes, refinement=2)
        require(
            second["lower"] > 0.80007 and abs(second["lower"] - res["lower"]) < 0.00001,
            "refined probability",
        )
        result["finer"] = second
    if auditor:
        result["audit"] = auditor(workspace, case, res, meta, args, terms, base, facets)
    return result
