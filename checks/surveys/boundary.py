"""Numerically challenge every probability cut by conditioning on the partner variable."""

from functools import lru_cache
import numpy as np
from scipy.special import ndtr
from common import require
from corner import cuts
from joint import joint


def phi(x):
    return np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi)


def integrate(x, y, r, t, d, alpha=0.0, n=52):
    """Integrate y+u>0 first. Differentiate along x = constant - alpha*y."""
    v, w = nodes(n)
    s = np.sqrt(1 - r * r)
    left = -y
    mid = d / t - y
    right = 11.0 + 0 * y
    require(np.min(left) > -10 and np.max(mid) < 10, "quadrature span")

    def piece(a, b, shift):
        u = (a + b)[..., None] * 0.5 + (b - a)[..., None] * v * 0.5
        f = (
            x[..., None] + r[..., None] * u + shift[..., None] * (u - mid[..., None])
        ) / s[..., None]
        weight = (b - a)[..., None] * w * 0.5 * phi(u)
        return np.sum(weight * ndtr(f), axis=-1), np.sum(weight * phi(f), axis=-1) * (
            shift - alpha
        ) / s

    lower, dl = piece(left, mid, t)
    upper, du = piece(mid, right, 0 * t)
    return lower + upper, dl + du + phi(y) * ndtr((x - r * y - d) / s)


@lru_cache(maxsize=4)
def nodes(n):
    return np.polynomial.legendre.leggauss(n)


def challenge(args, cert):
    C, up, down, charges, shift, info = args
    tilt = cert["rule"]["tilt"]
    a, b = tilt[:2]
    k = 1 - a * b
    if len(tilt) == 4:
        base, facets = cuts(args, tilt, True)
        t, d = tilt[2:]
    else:
        base, old = joint(C, up, down, charges, a, b, verbose=True)
        t, d = 1.0, 0.0
        facets = [(x, y, v, z, w, s, 1.0, 0.0) for x, y, v, z, w, _, s in old]

    def sd(x):
        return np.sqrt(np.sum((x @ C) * x, axis=-1))

    u, v, p, q = base
    r = (u @ C @ v) / (sd(u) * sd(v))
    vals = []
    for w in (0.0, shift):
        x, y = (w * u[-1] - p) / sd(u), (w * v[-1] - q) / sd(v)
        prob = integrate(x, y, r, t * sd(v) / sd(u), np.array(d) / sd(u), n=84)[0]
        other = cert["rule"]["opposite"] if w else cert["rule"]["base"]
        require(abs(prob - other) < 1e-9, "direct base probability")
        vals.append(float(prob))
    records = []
    for rows, c, partner, e, coef, sup, T, D in facets:
        su = sd(rows)
        sv = sd(partner)
        R = (rows @ C @ partner) / (su * sv)
        ht = k * sup - c - coef * e
        alpha = coef * sv / su
        slope, cut = T * sv / su, D / su

        def test(y, n=52):
            return integrate(ht / su - alpha * y, y, R, slope, cut, alpha, n)

        lo, hi = np.full_like(su, -1.65), np.full_like(su, 4.0)
        require(min(test(lo)[1]) > 0 and max(test(hi)[1]) < 0, "contact bracket")
        for it in range(32):
            m = (lo + hi) * 0.5
            msk = test(m)[1] > 0
            lo = np.where(msk, m, lo)
            hi = np.where(msk, hi, m)
        prob, grad = test(lo)
        ref = test(hi, 84)[0]
        require(
            max(prob) < 0.0499998
            and min(prob) > 0.04996
            and max(abs(prob - ref)) < 1.0e-9,
            "contact maximum",
        )
        corner = (1 + slope * R) / np.sqrt(1 + 2 * R * slope + slope**2)
        records.append(
            dict(
                count=len(prob),
                min_prob=float(min(prob)),
                max_prob=float(max(prob)),
                verification_error=float(max(abs(prob - ref))),
                alpha=[min(alpha), max(alpha)],
                max_abs_r=float(max(abs(R))),
                min_sd=float(min(su)),
                max_corner_corr=float(max(abs(corner))),
                max_sd=float(max(su)),
            )
        )
    return dict(probability=vals, checks=records), base, facets
