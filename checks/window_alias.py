"""A source profile ambiguity for finite strips. Pure Python, no data.

Positions are along the scan in mas. The two instrumental responses
are centred, positive, normalized and have the same second moment.
This is an example in a flexible response class. Gaia's actual calibration is unknown here.
"""

from math import atan, cos, exp, gamma, isclose, pi, sin, sqrt

R = 600.0
S = 600.0
WING = 1 / 80
CORE = 105.0
BETA = 4.5
CUT = 520.0


def require(test, message):
    if not test:
        raise ValueError(message)


def density(x, scale, power):
    c = gamma(power) / (sqrt(pi) * gamma(power - 0.5))
    return c / scale * (1 + (x / scale) ** 2) ** (-power)


def base(x):
    return (1 - WING) * density(x, CORE, BETA) + WING * density(x, S, 2.0)


def even(x, r):
    if abs(x) <= r:
        return 0.0
    return density(x, S, 2.0) * ((x * x - r * r) / (S * S + x * x)) ** 2


def moments(r):
    """Mass, absolute first moment and second moment of even(x,r)."""
    # Set x = S tan(t). J[n] integrates cos(t)^(2n) to pi/2.
    theta = atan(r / S)
    c = 1 + (r / S) ** 2
    j = [atan(S / r)]
    for n in (1, 2, 3):
        j.append(
            ((2 * n - 1) * j[-1] - sin(theta) * cos(theta) ** (2 * n - 1)) / (2 * n)
        )
    z = j[1] - 2 * c * j[2] + c * c * j[3]
    return (
        4 * z / pi,
        2 * S / (3 * pi * c),
        4 * S * S / pi * (j[0] - 2 * c * j[1] + c * c * j[2] - z),
    )


def witness(sign=1, radius=4.0):
    """Return instrumental kernels (lens, brightening only) and the lens image law."""
    require(sign in (-1, 1) and 0 < radius <= 4.0, "domain of this example")
    raw = (3 / sqrt(5) + 1) / 2, (3 / sqrt(5) - 1) / 2
    law = tuple(
        (weight / sum(raw), sign * radius * (root - 1) / 2)
        for weight, root in zip(raw, (sqrt(5), -sqrt(5)))
    )
    delta = sum(p * x for p, x in law)
    spread = sum(p * (x - delta) ** 2 for p, x in law)
    h = delta / 2
    m0, m1, m2 = moments(R)
    n0, _, n2 = moments(2 * R)
    b = n0 / m0
    d = n2 - b * m2
    require(0 < b < 1 and d > 0, "moment contrast")
    a = h / m1
    c = spread / (2 * d)
    extent = max(abs(h), *(abs(x - h) for _, x in law))
    lower = WING * (1 - extent / R) * exp(-3 * extent / S)
    budget = abs(a) + abs(c) * (1 + b)
    require(
        CUT + max(abs(x) for _, x in law) < R and budget < lower,
        "support or positivity",
    )

    def adjustment(x):
        e = even(x, R)
        return a * (e if x > 0 else -e) + c * (even(x, 2 * R) - b * e)

    def lens(x):
        return base(x + h) + adjustment(x)

    def rival(x):
        return sum(p * base(x + h - r) for p, r in law) - adjustment(x)

    # Analytical checks use the uncropped responses, before either scene.
    v = (1 - WING) * CORE**2 / (2 * BETA - 3) + WING * S * S
    second = v + h * h + c * d
    require(isclose(delta, sign * radius / 3, abs_tol=1e-14), "image mean")
    require(
        abs(-h + a * m1) < 1e-13 and abs(delta - h - a * m1) < 1e-13,
        "instrument origins",
    )
    require(abs(second - (v + h * h + spread - c * d)) < 1e-9, "instrument variances")
    return (
        lens,
        rival,
        law,
        dict(
            shift=delta,
            second_moment=second,
            absolute_tail_change_bound=abs(a) * m0 + 2 * abs(c) * n0,
            derivative_budget=budget,
            derivative_allowance=lower,
        ),
    )


def audit():
    for sign in (-1, 1):
        lens, rival, law, info = witness(sign)
        worst = 0.0
        for k in range(-5200, 5201):
            x = k / 10
            intensity = sum(p * lens(x - r) for p, r in law)
            worst = max(worst, abs(intensity - rival(x)))
        require(worst < 1e-15, "raw in-window intensity mismatch")
        require(
            abs(lens(50) - rival(50)) > 1e-5,
            "independent calibration should distinguish",
        )
        print(
            f"Shift {info['shift']:+.6f} mas, matched variance {info['second_moment']:.6f} mas^2, "
            f"largest grid intensity difference {worst:.3g} per mas"
        )
        print(
            f"Tail adjustment integral at most {info['absolute_tail_change_bound']:.7f}, "
            f"derivative budget {info['derivative_budget']:.7f} < {info['derivative_allowance']:.7f}"
        )


if __name__ == "__main__":
    audit()
