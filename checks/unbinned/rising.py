"""Support on the entire rising family using the acoustic experiment and density calibration."""

from decimal import Decimal as D
import numpy as np
from scipy.special import ndtr
from reference import a, bao
from common import require
from profiles import DENSITY, B


# The two calibrated 13-coordinate scores of the acoustic comparison.
WEIGHTS = {
    "matter": (
        ".78777390136181178485",
        "-7.5123107706607 -4.5339789725952 -1.7431668566852 -2.7354666665601 -0.2034188989595 0.0936100547499 4.9876379505328 2.1736402939101 6.4479367803880 0.5975351751270 1.3569826415300 2.2205838161632 16.8370554207475",
        "0",
    ),
    "shared": (
        ".77919910803625431037",
        "-8.6518453091726 -4.9233373773983 -1.8011738293847 -2.9355126117739 -0.1475433809433 0.1017837146843 5.4090256110425 2.3392550058982 6.9494358363819 0.6457164317372 1.4688966636359 2.4905443462592 19.1589091942799",
        "-1886.0119474312675",
    ),
}


def support(kind):
    # Fold the first cell into the height at its right. Then eliminate backwards by tangency.
    c, ws, _ = WEIGHTS[kind]
    w = list(map(D, ws.split()))
    c = D(c)
    m = D(".31")
    nodes = [a.BGS, *a.X]
    g = []
    h3 = []
    weights = []
    for j, (lo, hi) in enumerate(zip([a.ONE, *nodes[:-1]], nodes, strict=True)):
        weights.extend([sum(w[2 * max(1, j) - 1 :: 2]), w[2 * j] if j else D(0)])
        for f in [1, 3]:
            (g if f == 1 else h3).extend(
                [a.K * a.F(lo, hi, m, c, f), a.K * a.constant_h(hi, m, c) ** f]
            )
    require(w[0] < 0 and weights[0] < 0, "volume direction")
    v = (D(".295") * g[0] ** 2 * g[1]) ** (D(1) / 3)
    slope = (
        weights[0] * h3[0] / h3[1]
        + w[0] * v * (2 * h3[0] / h3[1] / g[0] + 1 / g[1]) / 3
    )
    constant = weights[0] * g[0] + w[0] * v - slope * g[1]
    weights[1] += slope
    for i in range(len(g) - 1, 1, -1):
        f = max(D(0), weights[i])
        r = h3[i] / h3[i - 1]
        constant += f * (g[i] - r * g[i - 1])
        weights[i - 1] += f * r
    support = constant + max(weights[1], D(0)) * a.K * a.constant_h(nodes[0], m, D(0))
    require(
        support > 0 and abs(weights[1]) < 1 and max(abs(v) for v in weights) < 1000,
        "range",
    )
    return float(support) + 1e-8, np.array(w, float)


def cover(kind="matter", metric="release", sigma=0.00225):
    c, w = support(kind)
    b = float(WEIGHTS[kind][-1])
    joint = kind == "shared"
    ac = np.array(bao.covariance(metric, True), float)
    vb = w @ ac @ w
    target = w @ np.array(bao.target(True), float)

    def top(m):
        f = c * np.sqrt(0.31 / m)
        if not joint:
            return f
        f *= (m / 0.30) ** 0.23
        # Tangent for the concave baryon factor, evaluated on both endpoints.
        u = min(0.025, max(0.020, B * (0.13 * f / (-b * B)) ** (1 / 0.87)))
        y = f * (u / B) ** 0.13
        return max(y + 0.13 * y * (v - u) / u + b * (v - B) for v in (0.020, 0.025))

    C = DENSITY if joint else np.diag([sigma**2, 0.0])
    s = np.sqrt(C[0, 0])
    lines = []
    for i in range(30):
        lo = 0.28 + i * 0.001
        hi = 0.28 + (i + 1) * 0.001
        slope = (top(lo) - top(hi)) / 0.001
        upper = max(top(t) + slope * (t - 0.30) for t in (lo, hi)) - target + 1e-7
        sd = np.sqrt(vb + [slope, b] @ C @ np.array([slope, b])) + 1e-9
        lines.append([upper + 1.644854 * sd, -s * slope, sd])
    intercept, gradient, sd = np.array(lines).T
    k = np.argmax(intercept / sd)
    x = np.linspace(-8, 8, 1601)
    envelope = np.max(
        (intercept - intercept[k])[:, None] + (gradient - gradient[k])[:, None] * x,
        axis=0,
    )
    loss = (
        np.maximum(envelope[1:], envelope[:-1]) @ np.diff(ndtr(x)) * 0.399 / np.sqrt(vb)
        + 2e-9
    )
    lower = ndtr(-intercept[k] / sd[k]) - loss - 1e-7
    return dict(
        support=c,
        target=target,
        sd=float(sd[k]),
        reference=int(k),
        loss=loss,
        lower=lower,
    )
