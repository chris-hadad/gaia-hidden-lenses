"""Normalization, response and two smooth nondecreasing histories invisible at every knot."""

from analytic import D, M0, R, ONE, BGS, X, ZERO, NEED, integrate, require
from bounds import Box, ip, power, quad
from candles import E, MAG, ln, precision, apply
from edges import level, target, target_v, vol, pt
from bias_limit import bracket


def metric(z, C):
    # The .309 witness in the point-experiment closure. The smooth versions approach these values.
    m = D(".309")
    u = bracket(
        lambda t: vol(level(ONE, BGS, m, t), pt(BGS, m, t)) - target_v(),
        ".7510479990052",
        "2e-13",
    )
    v = bracket(
        lambda t: level(ONE, BGS, m, u) + level(BGS, X[0], m, t) - target(ONE, X[0]),
        ".745158821961",
        "2e-12",
    )
    colors = []
    for w in z:
        x = ONE + w
        if x >= X[0]:
            colors.append(E(0))
        else:
            val = (
                level(ONE, x, m, u)
                if x < BGS
                else level(ONE, BGS, m, u) + level(BGS, x, m, v)
            )
            colors.append(MAG * ln(val / target(ONE, x)))
    W = precision(tuple(map(tuple, C)))
    e = [ONE] * len(C)
    P = apply(W, e)
    cross = ip(P, colors)
    den = ip(P, e)
    norm2 = ip(colors, apply(W, colors))
    uncal = (norm2 - cross.square() / den).sqrt()
    fixed = norm2.sqrt()
    sig = quad(C, e).sqrt() / len(e)
    normsd = 1 / den.sqrt()
    shift = -MAG * ln("1.12") / 2
    require(
        power(uncal).hi < D(".8") and power(fixed).lo > D(".8"),
        "normalization reversal",
    )
    color = colors[9] - colors[0]
    sd = E(C[0][0] + C[9][9] - 2 * C[0][9]).sqrt()
    # For the .309 copy, BGS is exact and the chosen cross correlation is along this contrast.
    cond = sd * D(".6")
    return dict(
        matched_shift=colors[0].show(10),
        contrast_with_nearest=color.show(10),
        necessary_SD_against_copy=(-colors[0] / Box.around(NEED, D("1e-25"))).show(10),
        contrast_sd=sd.show(10),
        conditional_sd=cond.show(10),
        contrast_power=power(color / sd).show(9),
        conditional_power=power(color / cond).show(9),
        offset=(-cross / den).show(10),
        common_sd=sig.show(10),
        fixed_shift_sd=normsd.show(10),
        profiled=uncal.show(9),
        false_fixed=fixed.show(9),
        profiled_simple_power=power(uncal).show(9),
        false_simple_power=power(fixed).show(9),
        rescaling_mag=shift.show(9),
        false_rescaling=(-shift / normsd).show(9),
        origin_difference_sd=(sig * (len(z) + 1)).show(9),
    )


def interpolate(z):
    # Quadratic C1 splines in a truncated-power basis. Full-rank solve with a pivot at each step.
    nodes = [ZERO] + z
    breaks = [(x + y) / 2 for x, y in zip(z[:-2], z[1:-1])]

    def row(y):
        return [ONE, y, y * y] + [max(ZERO, y - v) ** 2 for v in breaks]

    a = [row(y) + [D(-len(z)) if y == 0 else ONE] for y in nodes]
    n = len(a)
    for k in range(n):
        j = max(range(k, n), key=lambda i: abs(a[i][k]))
        a[j], a[k] = a[k], a[j]
        require(abs(a[k][k]) > D("1e-10"), "spline rank")
        a[k] = [t / a[k][k] for t in a[k]]
        for j in range(n):
            if j == k:
                continue
            w = a[j][k]
            a[j] = [t - w * u for t, u in zip(a[j], a[k])]

    def value(x):
        return sum(t * u[-1] for t, u in zip(row(x), a, strict=True))

    require(
        value(0) == -22 and all(abs(value(x) - 1) < D("1e-40") for x in z),
        "virtual knot",
    )
    return {
        s: str(value(D(s)).quantize(D("1e-12")))
        for s in (
            "0",
            ".01",
            ".025",
            ".05",
            ".075",
            ".10",
            ".125",
            ".15",
            ".20",
            ".25",
            ".50",
            ".8",
            "1",
            "2",
        )
    }


def area(k, intervals, Xend):
    stops = sorted(
        {ONE, Xend, *(t.exp() for pair in intervals for t in pair if t.exp() < Xend)}
    )

    def val(x):
        time = sum(max(ZERO, min(x.ln(), r) - v) for v, r in intervals)
        return 1 / (M0 * x**3 + R * x**4 + D(".69991") * (k * time).exp()).sqrt()

    return sum(integrate(val, x, y) for x, y in zip(stops, stops[1:]))


def smooth_controls():
    out = []
    for base, width, left, right in (
        (ONE, D(".012"), D(".012135"), D(".012140")),
        (D("1.05"), D(".0115"), D(".01160"), D(".01170")),
    ):
        first = base.ln() + D(".0002")
        last = base + D(".05")
        middle = base + D(".025")
        fixed = ((first, first + width), (first + 3 * width, first + 4 * width))

        def pulse(t):
            s = base.ln() + t
            return ((s, s + 2 * width),)

        require(
            first + 4 * width < last.ln() - D("1e-8")
            and D(".0002") < left < right < 2 * width,
            "pulse support",
        )
        # Convolve both profiles in log x with a nonnegative smooth kernel of radius 1e-12.
        # The cumulative log density changes by at most 3e-12 everywhere.
        for k in (D(".9"), D("1.5"), D(3)):
            tail = area(k, fixed, last)
            low = area(k, pulse(left), last) - tail
            high = area(k, pulse(right), last) - tail
            require(low < D("-1e-9") < D("1e-9") < high, "straddling pulses")
            original = Box.around(area(k, fixed, middle), D("1e-12"))
            early = Box(
                Box.around(area(k, pulse(left), middle), D("1e-12")).lo,
                Box.around(area(k, pulse(right), middle), D("1e-12")).hi,
            )
            change = MAG * ln(early / original)
            require(change.lo > 0, "hidden change")
            out.append(
                dict(
                    k=str(k),
                    start=str(base - 1),
                    width=str(width),
                    limits=[str(left), str(right)],
                    signs=[str(v.quantize(D("1e-14"))) for v in (low, high)],
                    mag=change.show(8),
                    average=(change / 4).show(8),
                )
            )
    return out
