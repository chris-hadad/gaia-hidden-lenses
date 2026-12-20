"""Check the complete synthetic pulse bounds. Standard library only, no optimizer."""

import json
from functools import lru_cache
from pathlib import Path

from intervals import (
    PI,
    S,
    checked,
    cos_of_pi,
    exp_pos,
    hull,
    larger,
    normal,
    quantile,
    ratio,
    scalar,
    sin_of_pi,
    smaller,
)

GRID = 10**9
OMEGA = PI / 60
ZERO = scalar(0)
T = ratio(795, 60)
M = 10 * 20 * 4 * 56 * 4 * 3 * 2 * 3
Z = (
    quantile(1644853626951, 10**12, ratio(1, 20)),
    quantile(5535681871163, 10**12, ratio(1, 20 * M)),
)
NEED = Z[1] + quantile(841621233573, 10**12, ratio(1, 5))
KINDS = {
    "rigid": (0, False),
    "500ppm": (500, False),
    "502ppm": (502, False),
    "weather": (0, True),
    "both": (500, True),
    "gap": (500, True),
}


def spectrum(wavelength):
    # Wavelength in hundredths of a micron. Identical scale cancels in each ratio.
    def occupation(t):
        return 1 / (exp_pos(ratio(1438776877503934, 10**9 * wavelength * t)) - 1)

    a, b = occupation(880), occupation(920)
    return 2 * (b - a) / (b + a)


SPANS = [spectrum(x) for x in (162, 250)]


def flash(j):
    # Integrate the reference unit-height pulse over [64j-27,64j+27] seconds.
    a, b = max(-128, 64 * j - 27), min(128, 64 * j + 27)
    if a >= b:
        return ZERO
    return (b - a + 128 * (sin_of_pi(b, 128) - sin_of_pi(a, 128)) / PI) / 108


def sq(x):
    return (x * x).positive()


def cert(density, weights, k, sub):
    """Backward oscillator recurrence on each constant density segment."""
    step = ratio(1, 60 * sub)
    rate = k * OMEGA
    z = sq(rate)
    co = cos_of_pi(k, 3600 * sub)
    sn = sin_of_pi(k, 3600 * sub)
    c1 = sn / rate
    c2 = (1 - co) / z
    mass = sum(map(abs, weights)) / 2
    kappa = ratio(4, 5)
    # x is the accumulated cosine transform, a the sine transform divided by rate.
    x = a = b = R = P = ZERO
    area = areaB = excess = flux_rate = hyp = moment = ZERO
    for j in reversed(range(795 * sub)):
        d = density[j]
        a1 = co * a + c1 * x + c2 * d
        x1 = co * x - rate * sn * a + c1 * d
        R1 = R + step * d
        b1 = (R1 - x1) / z
        area += abs(a) + abs(a1)
        areaB += abs(b) + abs(b1)
        flux_rate += abs(R) + abs(R1)
        if k == 1:
            excess += (
                OMEGA * larger(abs(b), abs(b1)) - kappa * abs(hull(a, a1))
            ).positive()
            P1 = P + step * (R + R1) / 2
            hyp += (sq(R) + sq(OMEGA * P)).root() + (sq(R1) + sq(OMEGA * P1)).root()
            moment += (j + 1) * (abs(P) + abs(P1))
            P = P1
        R, a, x, b = R1, a1, x1, b1
    checked(R.lo <= 0 <= R.hi, "half-band area")
    base = sq(step) * mass / 8
    eta = base * (1 + z * sq(T) / 2)
    # Direct B samples by the cosine recurrence, without cumulative trapezoid error.
    eta_b = base * T
    area = area * step / 2 + eta
    areaB = areaB * step / 2 + eta_b
    flux_rate = flux_rate * step / 2
    L = ratio(75, 10**5)
    W = ratio(3, 1000)
    if k == 1:
        D = excess * step + kappa * eta + OMEGA * eta_b
        price = sq(OMEGA) * (area + abs(b) + sq(D) / (4 * (1 - sq(kappa) / 2) * area))
        hyp = hyp * step / 2 + OMEGA * base
        moment = moment * sq(step) / 2 + T * base
        evolution = smaller(
            2 * (L + W * OMEGA) * flux_rate,
            2 * W * price + 2 * L * (hyp + 2 * sq(OMEGA) * moment),
        )
    else:
        price = sq(OMEGA) * (8 * (abs(b) + z * T * areaB / 4) + 14 * OMEGA * areaB) / PI
        evolution = 2 * (L + 4 * W * OMEGA / PI) * flux_rate
    return price, evolution


def support(js, weights, span, dynamic, sub):
    # Breakpoints in whole seconds. Cells are indexed by their left edge.
    density = [ZERO] * (795 * sub)
    for j, q in zip(js, weights, strict=True):
        for u in range(max(0, 64 * j - 27) * sub, (64 * j + 27) * sub):
            density[u] = q * 10 / 9
    checked((OMEGA * T).hi < 7 * S // 10, "frequency range")
    bounds = []
    for k in (1, 2):
        price, weather = cert(density, weights, k, sub)
        bounds.append(price * span + (weather if dynamic else ZERO))
    return larger(*bounds)


@lru_cache(maxsize=100000)
def primitive(j, t):
    # Integral of the clipped sine. Angle in units of pi,
    # with j longitude steps of pi/1536 and t seconds of spin.
    d = 115200
    n = abs(75 * j - 32 * t)
    checked(2 * n < 3 * d, "angular range")
    if 2 * n >= d:
        return PI * ratio(2 * n - d, 2 * d)
    return -cos_of_pi(n, d)


def map_difference(runs, js, span):
    # The two opposite, equator-on maps are constant from pole to pole.
    # Reflect longitude. A run [p,q] has its mirror [-q,-p].
    weights = {}
    p = -1536
    for count, val in runs:
        checked(
            type(count) is int
            and 0 < count <= 1536
            and type(val) is int
            and abs(val) <= GRID,
            "strip",
        )
        q = p + count
        for sector, delta in [(p, -val), (q, val), (-q, -val), (-p, val)]:
            weights[sector] = weights.get(sector, 0) + delta
        p = q
    checked(p == 0, "strip coverage")

    def delta(j):
        # Fixed continuous visibility integrated exactly over each box.
        return (
            sum(
                (
                    val * (primitive(x, 64 * j - 27) - primitive(x, 64 * j + 27))
                    for x, val in weights.items()
                    if val
                ),
                ZERO,
            )
            * span
            / (2 * GRID * OMEGA * ratio(54, 60))
        )

    half = {j: delta(j) for j in js if j >= 0}
    return [half[abs(j)] for j in js]


def evolving(slopes, js):
    if not slopes:
        return [ZERO] * len(js)
    n = len(slopes)
    checked(
        n == 256 and all(type(x) is int and abs(x) <= GRID for x in slopes),
        "weather slopes",
    )
    # Vertices in rational flux units. Subtract the center of their range.
    vertices = [0]
    for m in slopes:
        vertices.append(vertices[-1] + m)
    center = min(vertices) + max(vertices)
    step = ratio(795, n)
    unit = ratio(75 * 795, 10**5 * 60 * n * GRID)
    checked(
        (unit * (max(vertices) - min(vertices))).hi <= 3 * S // 500, "weather range"
    )

    # Primitive of twice the one-sided weather history in seconds.
    def integral(t):
        if t < 0:
            return -integral(-t)
        checked(t <= 795, "weather time")
        k = t * n // 795
        v = sum(vertices[i] + vertices[i + 1] - center for i in range(k)) * step
        if k < n:
            x = t - k * step
            v += x * (2 * vertices[k] - center) + sq(x) * slopes[k] / step
        return unit * v

    return [(integral(64 * j + 27) - integral(64 * j - 27)) / 54 for j in js]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), ZERO)


def action(js, x):
    # Apply known covariance without inverting it.
    c = [ratio(3**k, 5**k) for k in range(25)]
    v = [sum((c[abs(i - j)] * z for j, z in zip(js, x, strict=True)), ZERO) for i in js]
    return [(7 * z + 3 * t) / 400000 for z, t in zip(x, v, strict=True)]


def distance(js, d):
    # Propose a dual vector by float elimination. Certify the residual independently.
    n = len(d)
    rows = [
        [(7 * (i == j) + 3 * 0.6 ** abs(js[i] - js[j])) / 400000 for j in range(n)]
        + [v.middle()]
        for i, v in enumerate(d)
    ]
    for i, row in enumerate(rows):
        u = row[i]
        row[:] = [v / u for v in row]
        for j, other in enumerate(rows):
            if i != j:
                coeff = other[i]
                other[:] = [x - coeff * y for x, y in zip(other, row, strict=True)]
    v = [ratio(round(row[-1] * 10**10), 10**10) for row in rows]
    cv = action(js, v)
    diff = [x - y for x, y in zip(d, cv, strict=True)]
    lo = 2 * dot(d, v) - dot(v, cv)
    # The independent white component alone has eigenvalue 7/400000.
    hi = lo + sum(map(sq, diff)) * 400000 / 7
    return hull(lo, hi).root()


def prove(key, inputs, sub=2, detector=None):
    ppm, dynamic = KINDS[key]
    err = ratio(ppm, 10**6) if detector is None else detector
    js = [j for j in range(-12, 13) if key != "gap" or j != 0]
    checked(len(inputs) == 2 and 1 <= sub <= 16, "inputs")
    support_sum = ZERO
    coefficients = []
    difference = []
    event = []
    for band, span in zip(inputs, SPANS, strict=True):
        ai = band["direction"]
        checked(
            len(ai) == len(js)
            and all(type(x) is int and abs(x) <= 2 * GRID for x in ai)
            and ai == ai[::-1]
            and sum(ai) == 0
            and max(ai) > 0,
            "contrast",
        )
        a = [ratio(x, GRID) for x in ai]
        support_sum += support(js, a, span, dynamic, sub)
        coefficients += a
        mapper = map_difference(band["strips"], js, span)
        checked(dynamic == ("slopes" in band), "weather case")
        change = evolving(band.get("slopes", []), js)
        errs = band["response"]
        checked(
            len(errs) == (len(js) if ppm else 0)
            and all(type(x) is int and abs(x) <= GRID for x in errs),
            "response",
        )
        calibration = (
            [2 * err * ratio(x, GRID) for x in errs] if ppm else [ZERO] * len(js)
        )
        for j, m, c, p in zip(js, mapper, calibration, change, strict=True):
            pulse = flash(j) * span / (25 * SPANS[0])
            pair = m + c + p + ratio(band["offset"], 10**12)
            checked(abs(pair).hi < 2 * S, "light")
            event.append(pulse)
            difference.append(pulse - pair)
    sd = dot(coefficients, action(js * 2, coefficients)).root()
    instrument = err * sum(map(abs, coefficients))
    signal = dot(event, coefficients)
    lower = (signal - 2 * (support_sum + instrument)) / sd
    upper = distance(js * 2, difference)
    checked(0 < lower.lo <= upper.hi, "inverted bounds")
    bracket = hull(lower.lower(), upper.upper())
    return dict(
        distance=bracket.display(),
        power=[normal(bracket - z).display() for z in Z],
        passes=(lower.lo >= NEED.hi),
        fails=(upper.hi < NEED.lo),
    )


def run():
    records = json.loads(
        Path(__file__).with_name("witness.json").read_text(encoding="utf-8")
    )
    checked(records.keys() == KINDS.keys(), "case roster")
    result = {k: prove(k, records[k]) for k in KINDS}
    checked(
        result["500ppm"]["passes"] and result["502ppm"]["fails"], "80 percent change"
    )
    for n in (50118, 50124):
        ans = prove("500ppm", records["500ppm"], sub=4, detector=ratio(n, 10**8))
        checked(ans["passes" if n == 50118 else "fails"], "critical response bracket")
        result[str(n // 100) + "." + str(n % 100) + "ppm"] = ans
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
