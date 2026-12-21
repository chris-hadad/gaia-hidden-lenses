"""Reproduce a sufficient adaptive rule and a bound on all fixed seven-night calendars."""

from math import exp, fsum, log, pi, sqrt
from statistics import NormalDist

from three_orbits import DAYS, STATES, Orbit, check, combine, measurements, norm

CDF = NormalDist().cdf
Z = NormalDist().inv_cdf
TOL = 0.00002
PILOT = (-56, -54, 2)
A = (-52, -48, -46)
B = (-2, 4, 6)


def totals(rows, dates):
    return tuple(
        fsum(row[i] for day, row in zip(DAYS, rows) if day in dates) for i in range(3)
    )


def tangent(t, price):
    """Upper support of half the Gaussian excess payoff, as a function of squared distance."""
    a = log(price)
    z = sqrt(t) / 2 - a / sqrt(t)
    h = (CDF(z) - price * CDF(z - sqrt(t))) / 2
    slope = exp(-z * z / 2) / (4 * sqrt(2 * pi * t))
    intercept = h - slope * t
    check(
        price > 1 and t > 2 * sqrt(1 + a * a) - 2 and intercept > 0,
        "support conditions",
    )
    return slope, intercept


def upper(rows, extra=(0.0, 0.0)):
    """Optional independent ancillary data with the specified two mean-distance ceilings."""
    lam = 20.0
    p, b = tangent(10.3, lam)
    q, d = tangent(12.3, lam)
    low, high = 12.33, 22.33
    between = sorted(x + y - 2 * c for x, y, c in rows)
    check(
        low < fsum(between[:7]) - 7 * TOL and high > fsum(between[-7:]) + 7 * TOL,
        "check seven-night chord endpoints",
    )
    m = (CDF(-sqrt(high) / 2) - CDF(-sqrt(low) / 2)) / (high - low)
    r = CDF(-sqrt(low) / 2) - m * low
    scores = [p * x + q * y + m * (x + y - 2 * c) for x, y, c in rows]
    order = sorted(range(len(scores)), key=lambda i: -scores[i])
    total = fsum(scores[i] for i in order[:7])
    constant = lam * 0.01 / 2 + b + d + r + p * extra[0] ** 2 + q * extra[1] ** 2
    return dict(
        tangents=[[p, b], [q, d]],
        chord=[m, r],
        limits=[low, high],
        largest=[DAYS[i] for i in order[:7]],
        top_sum=total,
        maximum=constant + total + TOL,
        weights=scores,
    )


def chooser(rows):
    a, b, c = totals(rows, PILOT)
    gap = sqrt(a + b - 2 * c)
    shift = [(a - c) / gap, (b - c) / gap]
    mean = [sqrt(totals(rows, PILOT + A)[0]), sqrt(totals(rows, PILOT + B)[1])]
    lower = []
    for k in range(2):
        check(shift[k] > 0 and shift[k] < mean[k], "positive dependence")
        # Flip the pilot sign for B. Under the correct alternative both tests
        # are increasing in a shared one-dimensional Gaussian coordinate.
        lower.append(
            CDF(shift[k] - TOL - (0.68 if k == 0 else -0.68))
            * CDF(mean[k] - TOL - 2.58)
        )
    return dict(
        pilot=shift,
        means=mean,
        corr=[shift[i] / mean[i] for i in range(2)],
        lower=lower,
        size=2 * CDF(-2.58),
    )


def fixed(rows):
    dates = (-56, -54, -52, -48, -2, 2, 4, 6)
    a, b, _ = totals(rows, dates)
    # Tail division chosen without looking at any measurements.
    levels = [0.006, 0.004]
    powers = [CDF(sqrt(d) - TOL + Z(alpha)) for d, alpha in zip([a, b], levels)]
    return dict(dates=list(dates), levels=levels, lower=powers)


def reproduce():
    orbits = [Orbit(p) for p in STATES]
    for o in orbits:
        check(o.a * (1 - o.e) > 15 and o.e < 0.9 and o.inc < 60, "physical orbit")
        check(
            norm(combine(o.initial[0], o.location(0.0), v=-1)) < 1e-11, "initial state"
        )
    r = [o.position(365.0) for o in orbits]
    check(
        norm(combine(r[1], r[2], v=-1)) < 1e-6
        and norm(combine(r[0], r[1], v=-1)) > 20.99,
        "return geometry",
    )
    rows = measurements()
    report = dict(
        positions=r,
        orbital_elements=[[o.a, o.e, o.inc] for o in orbits],
        nights=list(DAYS),
        grams=rows,
        seven=upper(rows),
        eight=fixed(rows),
        six=chooser(rows),
    )
    check(
        report["seven"]["maximum"] < 0.80
        and min(report["eight"]["lower"]) > 0.80
        and min(report["six"]["lower"]) > 0.80
        and report["six"]["size"] < 0.01,
        "threshold",
    )
    return report


if __name__ == "__main__":
    import json

    print(json.dumps(reproduce(), indent=2, sort_keys=True, allow_nan=False))
