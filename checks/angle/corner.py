"""Three faces for a joint two-family test. Probabilities by bivariate normal rectangles."""

import numpy as np
from scipy.special import ndtr


from common import require
from joint import pdf, close_loss


def rectangle(x, y, r, quick=False):
    # Normalized Hermites avoid factorial overflow.
    limit = 0.92
    require(np.max(abs(r)) < limit, "triangle correlation")
    total = 0.0
    a = b = 1.0
    z = v = 0.0
    term = r
    n = 40 if quick else 360
    if not quick and np.max(abs(r)) < 0.20:
        n = 50
    for i in range(1, n + 1):
        total += term * a * b
        z, a = a, (x * a - np.sqrt(i - 1) * z) / np.sqrt(i)
        v, b = b, (y * b - np.sqrt(i - 1) * v) / np.sqrt(i)
        term = term * r * i / (i + 1)
    return ndtr(x) * ndtr(y) + pdf(x) * pdf(y) * total


def parts(x, y, r, dx=(1.0, 0.0), dy=(0.0, 1.0), quick=False):
    """Value, two first and three second derivatives under an affine map."""
    f = rectangle(x, y, r, quick)
    s = np.sqrt(1 - r * r)
    px = pdf(x) * ndtr((y - r * x) / s)
    py = pdf(y) * ndtr((x - r * y) / s)
    g = pdf(x) * pdf((y - r * x) / s) / s
    xx, yy = -x * px - r * g, -y * py - r * g
    a, b = dx
    c, d = dy
    return np.array(
        [
            f,
            px * a + py * c,
            px * b + py * d,
            a * a * xx + 2 * a * c * g + c * c * yy,
            a * b * xx + (a * d + b * c) * g + c * d * yy,
            b * b * xx + 2 * b * d * g + d * d * yy,
        ]
    )


def wedge(x, y, r, t, d, quick=False):
    # X,Y have unit variances, means x,y. Accept X>0,Y>0 and X+tY>d.
    e = np.sqrt(1 + 2 * t * r + t * t)
    q = (x + t * y - d) / e
    u = (1 + t * r) / e
    p = parts(x, q, u, dy=(1 / e, t / e), quick=quick)
    v = parts(x - d, q, u, dy=(1 / e, t / e), quick=quick)
    return p - v + parts(x - d, y, r, quick=quick)


def tangent(alpha, r, t, d, quick=False):
    require(np.min(alpha) > 0.01 and np.max(alpha) < 0.5, "boundary slope")
    x, y = -1.4 + 0 * alpha, 1.0 + 0 * alpha
    for i in range(10):
        F, a, b, c, f, h = wedge(x, y, r, t, d, quick=quick)
        g = b - alpha * a
        if i == 9:
            require(
                np.min(a) > 0.02
                and np.max(abs(F - 0.05)) < 1e-9
                and np.max(abs(g)) < 1e-9,
                "tangency",
            )
            return -x - alpha * y + 1e-5
        j = f - alpha * c
        k = h - alpha * f
        det = a * k - b * j
        x, y = x + (-(F - 0.05) * k + g * b) / det, y + ((F - 0.05) * j - g * a) / det


def reference(C, up, down):
    def one(rows):
        y, s = rows
        norms = np.sqrt(np.sum((y @ C) * y, axis=1))
        k = np.argmax(s / norms)
        return y[k] / norms[k], s[k] / norms[k], y / norms[k], s / norms[k]

    return one(up), one(down)


def core(C, R, tilt, quick=False):
    a, b, t, d = tilt
    k = 1 - a * b
    require(a > 0 and b > 0 and k > 0 and t > 0 and d >= 0, "geometry")
    (u, m, _, _), (v, n, _, _) = R
    P, Q = u - a * v, v - b * u
    p, q = np.sqrt(P @ C @ P), np.sqrt(Q @ C @ Q)
    r = P @ C @ Q / (p * q)
    g = k * m + p * tangent(a * q / p, r, t * q / p, d / p, quick)
    h = k * n + q * tangent(b * p / q, r, p / (t * q), d / (t * q), quick)
    cp, cq = (g - a * h) / k, (h - b * g) / k
    chance = wedge(-cp / p, -cq / q, r, t * q / p, d / p, quick)[0]
    return chance, (P, Q, cp, cq), r


def cuts(args, tilt, details=False, offset=0.0):
    C, up, down, guards, shift, info = args
    require(0 <= offset <= shift and not (details and offset), "target range")
    R = reference(C, up, down)
    chance, base, corr = core(C, R, tilt)
    P, Q, cp, cq = base
    a, b, t, d = tilt
    k = 1 - a * b
    if offset:
        ps = np.sqrt(P @ C @ P)
        qs = np.sqrt(Q @ C @ Q)
        chance = wedge(
            (offset * P[0] - cp) / ps,
            (offset * Q[0] - cq) / qs,
            corr,
            t * qs / ps,
            d / ps,
        )[0]
    losses = []
    facets = []
    for ref, u, v, x, y, w, T, D, idx in [
        (R[0], P, Q, cp, cq, a, t, d, [2]),
        (R[1], Q, P, cq, cp, b, 1 / t, d / t, [3]),
    ]:
        rows = k * ref[2] - w * v
        sd = np.sqrt(np.sum((rows @ C) * rows, axis=1))
        den = np.sqrt(v @ C @ v)
        r = rows @ C @ v / (sd * den)
        g = tangent(w * den / sd, r, T * den / sd, D / sd)
        bound = k * ref[3] + sd * g - w * y
        # Missing one of these faces or the beveled face costs at most two thin strips.
        slope = u - rows
        require(np.max(abs(np.delete(slope, idx, axis=1))) < 1e-12, "slope")
        # The nuisance changes the first score only, equally for every row of this list.
        dx = x - offset * u[0]
        dy = y - offset * v[0]
        shifted = bound - offset * u[0]
        A = close_loss(C, u, dx, shifted, slope, idx)
        B = close_loss(C, u + T * v, dx + T * dy + D, shifted + T * dy + D, slope, idx)
        # The diagonal can be the active constraint only in this narrow interval
        # of the fixed partner. Condition on the diagonal and all varying coordinates.
        W = np.vstack([u + T * v, np.eye(len(C))[idx]])
        W = W / np.sqrt(np.sum((W @ C) * W, axis=1))[:, None]
        gram = W @ C @ W.T
        cv = W @ C @ v
        sd2 = v @ C @ v - cv @ np.linalg.solve(gram, cv)
        require(
            np.min(np.linalg.eigvalsh(gram)) > 0.08 and sd2 > 0.1,
            "partner conditioning",
        )
        strip = min(1.0, 0.399 * D / (T * np.sqrt(sd2)) + 1.0e-6)
        losses.append([A, B * strip])
        facets.append((rows, bound, v, y, w, ref[3], T, D))
    if details:
        return base, facets
    return dict(
        base=float(chance),
        tilt=list(tilt),
        guards=guards,
        lost=losses,
        rotated=corr,
        lower=float(chance - np.sum(losses) - sum(guards) - 0.0003),
    )
