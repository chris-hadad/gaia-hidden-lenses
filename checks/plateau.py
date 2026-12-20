"""A second clock can expose one step and conceal another.
This comparison uses no variable surface. All times are seconds.
"""

from math import sin, pi
from check_pulse import SPANS, flash, ratio, checked


def box(t, exposure, height, half_width):
    a, b = t - exposure / 2, t + exposure / 2
    return height * max(0.0, min(b, half_width) - max(a, -half_width)) / exposure


def mean(t, exposure):
    a = max(-128, t - exposure / 2)
    b = min(128, t + exposure / 2)
    if a >= b:
        return 0.0
    return (
        0.5 * (b - a) + 64 / pi * (sin(pi * b / 128) - sin(pi * a / 128))
    ) / exposure


def shifted(exposure):
    checked(0 < exposure <= 64, "live time")
    z = pi * exposure / 256
    q = sin(z) / z / 2**0.5
    height = 0.02 * (1 + q)
    half = 96 - exposure / 2 + exposure * (1 - q) / (1 + q)
    return height, half


def matches(exposure=54):
    z = pi * exposure / 256
    k = sin(z) / z
    checked(0.5 < k < 1, "smoothing")
    peak = 0.02 * (1 + k)
    e = 0.01 * (1 - k)
    h, d = shifted(exposure)
    rows = []
    for band, span in enumerate(SPANS):
        r = (span / SPANS[0]).middle()
        for j in range(-12, 13):
            t = 64 * j
            y = r * 0.04 * mean(t, exposure)
            p = r * box(t, exposure, peak, 64)
            diff = e * r if 1 <= abs(j) <= 2 else 0.0
            checked(abs(y - p - diff) < 2.0e-16, "central formula")
            if exposure == 54:
                checked(
                    abs(y - (flash(j) * span / (25 * SPANS[0])).middle()) < 1.0e-15,
                    "signal",
                )
            # Pulse - b and step + b agree. A free constant reduces the requirement.
            equal = p + diff / 2
            checked(abs(y - diff / 2 - equal) < 2.0e-16, "centered")
            offset = e * r / 2
            adjust = (diff - offset) / 2
            checked(abs(y - adjust - (p + offset + adjust)) < 2.0e-16, "free level")
            if abs(j) > 1:
                checked(abs(y / 2) <= e * r / 2 + 2.0e-16, "three losses")
            y2 = r * 0.04 * mean(t + 32, exposure)
            p2 = r * box(t + 32, exposure, h, d)
            checked(abs(y2 - p2) < 2.0e-16, "half-step")
            rows.append(
                dict(
                    band=band,
                    time=t,
                    pulse=y,
                    plateau=p,
                    bias=diff / 2,
                    bias_with_level=adjust,
                    shifted_pulse=y2,
                    shifted_plateau=p2,
                )
            )
    return dict(
        center_height=peak,
        flank=e,
        half_height=h,
        full_duration=2 * d,
        shifted_area=h * 2 * d,
        complete=rows,
    )


def verify():
    table = matches()
    e = (1 - flash(0)) / 50
    # e = (0.04 - 0.04 * flash(0)) / 2. Each side pays half.
    for band, span in enumerate(SPANS):
        cost = e * span / SPANS[0] / 2
        a = max(row["bias"] for row in table["complete"] if row["band"] == band)
        checked(
            abs(a - cost.middle()) < 1.0e-15 and cost.hi < ratio(359, 10**6).lo,
            "error cap",
        )
    checked(len(table["complete"]) == 50, "both bands")
    return table


if __name__ == "__main__":
    print(verify()["full_duration"])
