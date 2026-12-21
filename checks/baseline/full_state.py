"""Deterministic overlap of 3D states, with window, raw observations and all missing positions."""

from math import asin, expm1, log, log1p, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.stats import binom
from scipy.optimize import brentq
from .common import require
from .response import Pair, U
from .fit_check import Instrument

E = 0.9
SQ = 1 - E**2
G = 1.15
LOW, HIGH = 8000.0, 12000.0
W = log(HIGH / LOW)
WIDE = log((HIGH + 4) / (LOW - 4)) / W
PAD = 0.2
EDGE = (
    max(
        log((LOW + PAD) / LOW) + log(HIGH / (HIGH - PAD)),
        log(LOW / (LOW - PAD)) + log((HIGH + PAD) / HIGH),
    )
    / W
)
LOST = (HIGH**2 - LOW**2) / (2 * W * 125000**2) * (2 / (1 + sqrt(SQ))) / 1.28
RISK = 0.01


def gap(D):
    u = (D * D - 1) / (D * D + 1) / E
    require(0 <= u < 1, "clock")
    return 2 * (asin(u) + u * sqrt(1 - u * u)) / pi


def allowed(s):
    return sqrt(max(0.0, 1.0 - SQ / (s * (2 - s)))) if 0 < s < 2 else 0.0


def scalar(s):
    return (
        2 * sqrt(s) * (2 - s) ** 1.5 * allowed(s) / (E * E * pi) if 0 < s < 2 else 0.0
    )


def integrated():
    # Orthogonal quadrature. Work in physical km/s for the velocity density.
    R = 10000.0
    v0 = 2 * pi * U / sqrt(R)
    threshold = v0 * sqrt(2 * G**2 / (1 + G**2))

    def pdf(v, scale):
        a = (v / scale) ** 2
        return scalar(a) * 2 * v / (scale * scale)

    def clipped(v):
        return min(pdf(v, v0), pdf(v, G * v0))

    def integral(fn, a, b):
        return quad(fn, a, b, epsabs=2e-13, epsrel=2e-13)[0]

    direct = integral(clipped, G * v0 * sqrt(1 - E), threshold) + integral(
        clipped, threshold, v0 * sqrt(1 + E)
    )
    base = integral(scalar, 1 - E, 1 + E)
    require(
        abs(base - 1) < 1.0e-11 and abs(direct + gap(G) - 1) < 1.0e-11, "state overlap"
    )

    # A second calculation of the maximum area cut, independent of disc geometry.
    def possible_maximum(x):
        def antiderivative(t):
            y = t / (125000 * x)
            root = sqrt(1 - y * y)
            return root + log(y / (1 + root))

        return (antiderivative(HIGH) - antiderivative(LOW)) / W

    loss = 1 - integral(lambda s: scalar(s) * possible_maximum(2 - s), 1 - E, 1 + E)
    common = integral(
        lambda s: scalar(s / G**2) / G**2 * possible_maximum(2 - s),
        G**2 * (1 - E),
        threshold**2 / v0**2,
    )
    common += integral(
        lambda s: scalar(s) * possible_maximum(2 - s), threshold**2 / v0**2, 1 + E
    )
    require(
        0 <= loss <= LOST and 1 - gap(G) - loss - 1e-12 <= common <= 1 - gap(G) + 1e-12,
        "truncated overlap",
    )
    return dict(
        speed_kms=v0,
        threshold_kms=threshold,
        full=direct,
        normalized=base,
        loss=loss,
        matched=common,
        conditional=common / (1 - loss),
    )


def sufficient_for_ideal():
    # Ideal snapshot experiment at true projected radius, no companions, same shape.
    # No position information needed on misses. Both the censored count and its complement
    # are ratios on geometric members, with the exact mean delivery specified.
    def integrate(thresh):
        return quad(scalar, thresh, 1 + E, epsabs=5e-14, epsrel=1e-13)[0]

    p0 = integrate(2 * G**2 / (1 + G**2))
    p1 = integrate(2 / (1 + G**2))
    require(abs(p1 - p0 - gap(G)) < 1.0e-11, "ideal gap")
    # Charge the support loss conservatively. Naive intervals would cost it twice.
    # Tail probability under the faster law can lose LOST. Under the null none is lost.
    u = p0 / (1 - LOST) + 1e-9
    cases = []
    for completion in (0.8, 0.81, 0.85, 0.875, 0.90, 0.925, 0.95, 0.975, 1.0):
        v = max(0.0, (p1 - LOST) / (1 - LOST) - (1 - completion) - 1e-9)

        def trial(n):
            m = int(binom.isf(0.01 - 1e-9, n, u)) + 1
            return dict(
                n=n,
                threshold=m,
                size=float(binom.sf(m - 1, n, u)) + 1e-10,
                power=max(0.0, float(binom.sf(m - 1, n, v)) - 1e-10),
            )

        at = trial(800)
        require(at["size"] <= 0.01, "size")
        case = dict(completion=completion, low=v, at=at)
        if v > u:
            for n in range(100, 30001, 50):
                hit = trial(n)
                if hit["power"] >= 0.8:
                    case["sufficient"] = hit
                    break
        cases.append(case)
    return dict(uncut=[p0, p1], max_null=u, pricing=cases)


def instrument(kind):
    p = Pair(kind)
    joint = Instrument(kind)
    # Raw difference scans at both dates, more informative than the fitted summaries.
    sig = np.r_[joint.old.rms, joint.new.rms] * sqrt(2 * (1 - 0.12)) * 0.15
    times = abs(joint.times)
    accdiff = 4 * pi * pi * (G**2 - 1) / LOW**2
    jerk = 2 * 0.123e-6 / 7990
    max_shift = accdiff * times**2 / 2 + jerk * times**3 / 3
    raw = float(np.linalg.norm(max_shift / sig) / sqrt(2 * pi))
    check = np.r_[p.old.stdev * 1.1, p.new.stdev * DILATION[kind]]
    require(np.max(abs(sig - check * sqrt(1.76) * 0.15)) < 1.0e-12, "SD")
    normal = np.linalg.norm(p.poly[2][4:6], ord=2)
    worst_sd = np.sqrt(np.linalg.eigvalsh(p.S[4:6, 4:6]))
    require(
        max(times) < 28
        and normal < 3
        and min(worst_sd) > 0.0015
        and max(worst_sd) < 0.01,
        "instrument",
    )
    small = abs(p.new.times - p.epoch)
    require(
        max(small) < 2.8
        and np.linalg.norm(p.new.operator[:2], axis=(0, 2)).sum() < 2.1,
        "response",
    )
    # Two exact-state orbits, provisional position using acceleration and jerk.
    # The constant-magnitude position shift scales as t^-2 and t^(-7/2)
    # for the projected log radius t with fixed e, E and viewing angles.
    h2 = (60 * 3 / 2) / (LOW - 4) ** 3
    h3 = 2.1 * 2.8**3 / 6 * jerk / (LOW - 4)
    h = h2 + h3
    require(h < 2e-10, "distortion")
    derivative = 2 * h2 + 3.5 * h3
    boundary = (log1p(h) - log1p(-h)) / W
    density = -expm1(2 * log1p(-derivative) - 2 * log1p(h))
    fourth = 24 * 60 * 0.123**2 / 7990**4 + 2 * 60 * 1e-6 / 7990**3
    tv4 = (2.1 * 2.8**4 / 24) * fourth / 0.0015 / sqrt(2 * pi)
    tvx = 2 * (boundary + WIDE * (density + tv4) + 1.0e-15)
    clow = ((1 - gap(G) - LOST - EDGE) * (1 - raw) - 1.0e-12) / (
        1 - LOST + EDGE + 1.0e-12
    )
    require(clow > 0.80, "overlap")
    # X total variation controls membership and the maximal downstream information.
    div = tvx / (1 - LOST - EDGE - 1e-12)
    original = tvx * W / log(125000 / 3800)
    # Difference in masses of the selected packet and the unselected X remainder
    # relative to one common conditional law is controlled by the binary status TV.
    per = original + (1 + EDGE) * W / log(125000 / 3800) * div
    return dict(
        kind=kind,
        baseline=p.span,
        units_mas=float(max(max_shift) / 0.15),
        raw_tv=raw,
        normal_norm=float(normal),
        position_sigma_AU=worst_sd.tolist(),
        slope_cost=derivative,
        size_edge=EDGE,
        distortion=h,
        position_boundary=boundary,
        interior=density,
        quartic=tv4,
        position_tv=tvx,
        conditional_tv=div,
        common=clow,
        power_800=RISK + 800 * div,
        power_8000_attempts=RISK + 8000 * per,
    )


DILATION = {"long": 1.2, "short": 1.37}


def evaluate():
    require(EDGE < 0.000104 and LOST < 0.0069 and WIDE < 1.003, "window")
    q = integrated()
    critical = brentq(lambda x: gap(x) - 0.2, 1.0, 1.3)
    require(abs(gap(critical) - 0.2) < 1.0e-12, "clock")
    result = dict(
        gap=gap(G),
        critical=critical,
        loss_upper=LOST,
        edge=EDGE,
        integral=q,
        ideal=sufficient_for_ideal(),
        measurements={k: instrument(k) for k in ("long", "short")},
    )
    print(result)
    return result
