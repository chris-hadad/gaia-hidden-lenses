"""Scalar checks using just the released moments, extrema, prices and lookup functions."""

from math import erfc, exp, fsum, log, pi, sin, sqrt, hypot
from .common import data, require
from . import depth, bounded, arc_price, angular_weight, ellipse

NUMERIC = 2.0e-8
NAMES = {
    "solo",
    "sky",
    "late",
    "drift",
    "primary",
    "blend",
    "mixed",
    "known",
    "knownblend",
}


def tail(n, k, p):
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    require(0 < p < 1, "Probability")
    mode = int((n + 1) * p)
    weights = [0.0] * (n + 1)
    weights[mode] = 1.0
    odds = p / (1 - p)
    for j in range(mode, n):
        weights[j + 1] = weights[j] * (n - j) * odds / (j + 1)
    for j in range(mode, 0, -1):
        weights[j - 1] = weights[j] * j / ((n - j + 1) * odds)
    return fsum(weights[k:]) / fsum(weights)


def checked_depth():
    record = data("draw")
    require(record["chosen"] == dict(cut=1.90, sd=1.25, hits=109), "Depth settings")
    factors = [1, -1] * 4
    times = [(j - 3.5) / 2 for j in range(8)]
    w = [(v + 2 * t / 10.5) / (8 - 4 / 10.5) for v, t in zip(factors, times)]
    require(
        max(abs(a - b) for a, b in zip(record["fit_weights"], w, strict=True))
        < 1.0e-11,
        "Fit weights",
    )
    require(
        abs(record["ideal_coordinate_sd"] - 1.25 * sqrt(8 - 4 / 10.5)) < 1.0e-12,
        "Depth precision",
    )
    p = depth.prices()
    ceiling = {r["sigma"]: r["ceiling"]["800"] for r in p["records"]}

    def hit(m):
        return 0.4 * (
            erfc((1.90 - m) / (sqrt(2) * 1.25)) + erfc((1.90 + m) / (sqrt(2) * 1.25))
        )

    alpha = tail(800, 109, hit(0.257) + NUMERIC) + NUMERIC
    beta = tail(800, 109, hit(0.770) - NUMERIC) - NUMERIC
    require(alpha < 0.009939 and beta > 0.96930, "Depth count")
    require(
        ceiling[None] < 0.0403 and ceiling[3] < 0.497 and ceiling[5] < 0.131,
        "Observation limit",
    )
    special = bounded.bound()
    require(
        special["power_cap"] < 0.341
        and special["known"]["power"] > 0.9581
        and special["known"]["size"] < 0.00882,
        "Bounded reference",
    )
    return dict(
        no_reference=ceiling[None],
        sigma3=ceiling[3],
        size=alpha,
        power=beta,
        small_offsets=special["power_cap"],
        calibrated=special["known"]["power"],
    )


def moments(evidence, score, sign):
    require(sign in (-1, 1), "Direction")
    eps = sqrt(log(2.0e6) / (2 * 16777216))
    t = evidence["tilt"]
    require(0 < t <= 0.22, "Positive tilt")
    raw = []
    for s in score:
        x = s * sign
        v = exp(t * x)
        raw.append([v, -v, v * x, -v * x, -v * x * x])
    low, high = evidence["mass"]
    require(0 < low <= high <= 1.00000001, "Eligible denominator")
    bounds = []
    for col, center, fee, h in zip(
        zip(*raw),
        evidence["center"],
        evidence["charge"],
        evidence["gross"],
        strict=True,
    ):
        lo, hi = min(col), max(col)
        require(fee >= 0 and lo - 1.0e-12 <= center <= hi + 1.0e-12, "Adjustment")
        z = h + (hi - lo + fee) * eps
        limit = NUMERIC + min(hi, center + z / (low if z >= 0 else high))
        require(limit >= lo, "Inconsistent upper moment")
        bounds.append(limit)
    m, q, c, d, e = bounds
    require(m >= -q > 0 and c >= -d, "Paired moments")
    return m, max(0.0, -e / m - (max(c, d) / q) ** 2 - NUMERIC)


def decision(trial, score):
    n = trial["n"]
    require(type(n) is int and n > 0 and len(trial["bounds"]) == 2, "Trial")
    width = max(score) - min(score)
    require(0 < width <= 6.75, "Score width")
    tau = 0.9 * width
    result = []
    for z, sign in zip(trial["bounds"], [1, -1]):
        m, v = moments(z, score, sign)
        lam = z["tilt"]
        # Left rectangles up to pi/width, then a Gaussian tail.
        end = pi / width

        def value(x):
            return exp(
                -0.5 * (tau * x) ** 2 - 2 * n * v * (sin(width * x / 2) / width) ** 2
            ) / hypot(lam, x)

        r = 4096
        integral = fsum(value(k * end / r) for k in range(r)) / (r * width)
        integral += exp(-0.5 * (tau * end) ** 2) / (pi * (tau * end) ** 2)
        log_p = (
            n * log(m)
            + 0.5 * (lam * tau) ** 2
            + log(min(1.0, integral + NUMERIC))
            + NUMERIC
            - sign * lam * trial["cut"]
        )
        result.append(min(1.0, exp(min(0.0, log_p)) + NUMERIC))
    size, power = result[0], 1 - result[1]
    require(
        abs(size - trial["size"]) < 1.0e-10 and abs(power - trial["lower"]) < 1.0e-10,
        "Reported tails",
    )
    require(size <= 0.01 and power >= 0.80, "Unmet decision goals")
    return size, power


def calibrated():
    scores = data("scores")
    tests = data("forecasts")
    require(scores.keys() == tests.keys() == NAMES, "Missing rules")
    out = {}
    for name, rows in tests.items():
        key = scores[name]
        require(
            len(key)
            == (406 if name.startswith("known") else (526 if name == "solo" else 766)),
            "Cells",
        )
        require(len(rows) == 2 and rows[0]["n"] == 800, "Missing costs")
        result = [decision(r, key) for r in rows]
        out[name] = (result[0][1], rows[1]["n"])
    return out


def lower(n, k):
    """One-sided lower binomial limit, including the simulation charge."""
    a, b = 0.0, 1.0
    for _ in range(52):
        x = 0.5 * (a + b)
        if tail(n, k, x) <= 0.000002:
            a = x
        else:
            b = x
    return max(0.0, a - 1.0e-8)


def failure_results():
    f = data("failures")
    for row in f.values():
        require(
            0 < row["complete"] <= row["eligible"]
            and 0 <= row["missed"] <= row["eligible"]
            and row["groups"] == row["eligible"] // 800
            and all(0 <= k <= row["groups"] for k in row["decisions"].values()),
            "Impossible totals",
        )
    pairs = [
        ("base", "known"),
        ("slow-period", "sky"),
        ("inner-ellipse", "mixed"),
        ("prefer-fast", "mixed"),
    ]
    hits = [f[k]["decisions"][s] for k, s in pairs]
    require(
        hits == [547, 482, 603, 136] and f["centroid"]["decisions"]["known"] == 1,
        "Negative controls",
    )
    return [lower(f[k]["groups"], h) for h, (k, _) in zip(hits, pairs)]


def endpoint(counts):
    """Transfer the geometric incidence test across displaced selection."""
    n = counts["draws"]
    require(
        n == 2**23 and len(counts["eligible"]) == len(counts["hidden"]) == 2,
        "Calibration size",
    )
    bands = log((12001.38 * 8001.38) / (11998.62 * 7998.62)) / log(12001.38 / 7998.62)
    require(bands < 0.00142, "Geometry")
    values = []
    for g, h in zip(counts["eligible"], counts["hidden"]):
        upper = (h - 0.20 * g) / n + sqrt(-log(0.00025) / (2 * n)) + NUMERIC
        require(0 <= h <= g <= n and upper + 0.00142 < 0, "No endpoint cap")
        values.append(upper)
    require(values[0] < -0.00253 and values[1] < -0.03543, "Incidence margins")
    return values


def universal():
    endpoint(data("results")["occupancy"])
    # The smaller of both upper limits avoids enlarging the noise
    # scale when we extend the integral beyond the measured cut.
    require(
        (1 + arc_price.LENGTH) * 12001.38 > 12002
        and min(12000.0, (1 + arc_price.LENGTH) * 12001.38) <= 12002,
        "Radius cap",
    )
    arc = arc_price.evaluate()
    row = next(
        r
        for r in arc["rows"]
        if r["noise"]["interval"] == 9 and r["noise"]["mas"] == 0.05
    )
    require(row["net"] > 0.84570 and row["test"]["size"] <= 0.01, "Four positions")
    require(abs(arc["supply"] - tail(800, 610, 0.8)) < 1.0e-13, "Completion")
    shape = angular_weight.comparison()
    other = next(r["price"] for r in shape["rows"] if r["h"] == 9 and r["mas"] == 0.05)
    require(other["test"]["n"] == 2143 and other["package"] == 2831, "Wide shapes")
    extra = ellipse.evaluate()
    costs = [
        r["geometric"]
        for r in extra["ellipse"]
        if r["model"]["e"] == 0.1 and r["model"]["step"] in (9, 12)
    ]
    require(costs == [8647, 2140], "Inner ellipses")
    return dict(four=row["net"], wide_shapes=other["package"], extra=costs)


def check():
    data("settings")
    data("choices")
    return dict(
        depth=checked_depth(),
        timing=universal(),
        simulated=calibrated(),
        lower_limits=failure_results(),
    )
