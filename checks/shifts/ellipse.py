"""No frequency grid. Enclose each Fourier harmonic over whole period and eccentricity intervals."""

from math import pi, exp, log, sqrt, sin, factorial, ceil
from functools import lru_cache
from . import arc_price as a

# The larger possible displacement requires a wider geometric band.
INNER = 0.99920
OUTER = 1.00080
DEN = 0.99460
EDGE = 0.00158
LENGTH = 0.000191
HIDDEN = OUTER * 0.20 + EDGE
KMAX = 16


def check_bands():
    s = 1.52
    width = log(1.5)
    R = 5.5 * 0.5 / (2 * a.U * sin(5.5 * pi / 80))
    a.check(
        1.1 * R + 0.02 < s and 1.1 * (0.6 * 80**2) ** (1 / 3) < 18.0, "expanded sky"
    )
    upper = log((12000 + s) / (8000 - s)) / width
    lower = log((12000 - s) / (8000 + s)) / width
    loss = a.normalizations()["upper_axis_loss"]
    a.check(
        INNER < lower
        and upper < OUTER
        and upper - lower < EDGE
        and lower - loss > DEN
        and s / (8000 - s) < LENGTH,
        "expanded geometry",
    )
    return [lower, upper, loss, R]


def coefficients(e):
    def b(k):
        w = k * e / 2
        return w ** (k - 1) / factorial(k - 1) + w ** (k + 1) / factorial(k + 1)

    return [b(k) for k in range(2, KMAX + 1)], b(KMAX + 1) / 0.8


def cell(x0, x1, h, e):
    terms, tail = coefficients(e)
    # For the fundamental, |J_0(e)-J_2(e)| and the other velocity coefficient.
    fundamental = sqrt(1 - e * e) * (1 - 3 * e * e / 8)
    dmin = (4 / 3) * sin(x0) ** 2 * sin(x1) / x1 * fundamental
    b = 3 / (4 * sin(x0) ** 2) - 0.9
    ratio = 1 / sin(x0) ** 2
    leakage = tail * max(1.0, ratio - 1)
    dmin -= 4 * tail / 3
    for k, amp in enumerate(terms, 2):
        mid = abs(sin(k * (x1 + x0) / 2))
        eps = k * (x1 - x0) / 2 + 1.0e-14
        top = min(1.0, mid + eps)
        low = max(0.0, mid - eps)
        sinc = min(1.0, top / (k * x0))
        # C = W - b(P) D with the fundamental cancelled exactly,
        # then maximize this harmonic over the whole subinterval.
        leakage += (
            amp
            * sinc
            * max(abs(1 - (low / sin(x1)) ** 2), abs(1 - (top / sin(x0)) ** 2))
        )
        dmin -= amp * sinc * 4 * top**2 / 3
    dmin -= 1.0e-10
    leakage += 1.0e-10
    a.check(dmin > 0, "difference vector zero is not excluded")
    T = x1 * 5.5 / h
    vc = 0.5 * T / sin(T)
    return b + leakage / dmin + 1.0e-10, vc * leakage + 1.0e-10, dmin


@lru_cache(None)
def bands(h, e, count=192):
    a.check(0 <= e <= 0.10 and 5 <= h <= 12, "physical support")
    left = pi * h / 80
    # Widen the endpoints. There is no sampling assumption inside a cell.
    return tuple(
        cell(
            left * (1 + i / count) - 1.0e-14,
            left * (1 + (i + 1) / count) + 1.0e-14,
            h,
            e,
        )
        for i in range(count)
    )


def model(h, mas, e, mass, drift, noise):
    a.check(0 <= mass <= 0.14 and 0 <= noise <= 0.5 and drift >= 0, "stress settings")
    row = a.noise(h, mas)
    m = (1 + noise) * row["first_velocity_sd"]
    d = (1 + noise) * row["difference_sd"]
    cells = bands(h, e)
    vr = max(sqrt((b * d) ** 2 + q * q / 2) for b, q, _ in cells)
    r = sqrt(m * m + vr**2) * sqrt(12002) / (2 * pi * a.U)
    gap = a.U * 2.0e-6 * 0.123 / 7990 * 10 * h * h / 24
    a.check(
        4 * pi**2 * 1.14 * a.POWER / 7990**2 < 1.0e-6
        and sqrt(8 * pi**2 * 1.14 * a.POWER / 7990) < 0.123
        and 7998.48 - 0.123 * (3 + 3 * h) > 7990,
        "wide support",
    )
    return dict(
        step=h,
        mas=mas,
        e=e,
        half_mass=mass,
        bias_kms=drift,
        noise_fraction=noise,
        base=m * sqrt(12002) / (2 * pi * a.U),
        hidden=r,
        rv_proxy=vr,
        d_ratio_min=min(z[2] for z in cells),
        bmax=max(z[0] for z in cells),
        Cmax=max(z[1] for z in cells),
        delta=(drift / a.U + 1.0e-6 * (3 + 1.5 * h)) * sqrt(12002) / (2 * pi),
        tv=gap / ((1 - noise) * row["difference_sd"] * sqrt(2 * pi)),
    )


def exponents(row):
    m = a.moments()
    order = a.ORDER
    drift = row["delta"]
    f = 1 + row["half_mass"]
    g = a.POWER * (1 - row["half_mass"])
    z = drift / sqrt(m[1])
    A = (1 + LENGTH) * (1 + z) * f
    C = (1 + LENGTH) * (1 + 1 / z) * drift**2
    hidden = [
        min(OUTER * m[j], HIDDEN * 1.9**j, sqrt(HIDDEN * OUTER * m[2 * j]))
        for j in range(order + 1)
    ]
    pos = []
    neg = []
    for i in range(1, 121):
        lam = i / 200

        def expand(sd):
            v = 1 / (1 - 2 * lam * sd**2)
            B = exp(lam * C * v) * sqrt(v)
            t = lam * A * v
            return (
                [B * t**j / factorial(j) for j in range(order + 1)],
                B * exp(1.9 * t) * (1.9 * t) ** (order + 1) / factorial(order + 1),
            )

        if 1 - 2 * lam * row["hidden"] ** 2 <= 0.2:
            continue
        p = expand(row["base"])
        q = expand(row["hidden"])
        base = OUTER * (sum(x * y for x, y in zip(m, p[0])) - 1 + q[1])
        hit = sum((y - x) * z for x, y, z in zip(p[0], q[0], hidden))
        pos.append((lam, log(1 + (base + hit) / DEN + a.PAD)))
    for j in range(1, 201):
        eta = j / 1000
        if (
            2
            * eta
            * (1 + LENGTH)
            * (sqrt(1.9 * a.POWER * (1 + row["half_mass"])) + drift) ** 2
            > 1
        ):
            continue
        # The lower comparison holds at the smallest possible speed.
        # Use (sqrt(g)*|y| - delta)_+, then integrate the subtracted error.
        val = sum(-((-eta * g) ** i) * m[i] / factorial(i) for i in range(1, order + 1))
        loss = eta * (0.00091 * g + LENGTH * g * m[1] + 2 * drift * sqrt(g * m[1]))
        neg.append((eta, log(1 - (INNER * val - loss) / OUTER + a.PAD)))
    return pos, neg


def price(h, mas, e, mass=0.0, drift=0.0, noise=0.0):
    row = model(h, mas, e, mass, drift, noise)
    pos, neg = exponents(row)

    def test(n):
        tv = row["tv"] * sqrt(n)
        alpha = 0.01 - tv - 4 * a.PAD
        if alpha <= 0 or not pos or not neg:
            return None
        C, x, z = min(((n * s - log(alpha)) / t, t, s) for t, s in pos)
        f, y, w = min((n * s + t * C, t, s) for t, s in neg)
        return dict(
            n=n,
            threshold=C,
            positive=x,
            negative=y,
            moments=[exp(z), exp(w)],
            tv=tv,
            size=tv + exp(n * z - x * C) + a.PAD,
            power=max(0.0, 1 - exp(min(0.0, f)) - tv - a.PAD),
        )

    g = test(610)
    result = dict(
        model=row, reference=g, net=a.supply(800, 610) * g["power"] if g else 0.0
    )

    def ok(n):
        t = test(n)
        return t and t["power"] > 0.84 and t["size"] < 0.01

    lo, hi = 0, 610
    while hi < 78080 and not ok(hi):
        lo, hi = hi, hi * 2
    if ok(hi):
        while hi > lo + 1:
            m = (lo + hi) // 2
            if ok(m):
                hi = m
            else:
                lo = m
        k = log(25.0)
        n = ceil((hi + k + sqrt(k * k + 2 * hi * k)) / 0.8) + 1
        result.update(sufficient=test(hi), geometric=n)
        a.check(a.supply(n, hi) > 0.96, "supply")
    return result


def evaluate():
    return dict(
        support=check_bands(),
        period_cells=192,
        ellipse=[
            price(h, 0.05, e)
            for h in (6, 8, 9, 10, 11, 12)
            for e in (0.0, 0.01, 0.025, 0.05, 0.075, 0.1)
        ],
        mass=[
            price(9, 0.05, 0.0, mass=m)
            for m in (0.0, 0.005, 0.01, 0.03, 0.06, 0.10, 0.14)
        ],
        velocity=[
            price(9, 0.05, 0.0, drift=m)
            for m in (0.0001, 0.0005, 0.001, 0.002, 0.005, 0.01)
        ],
        noise=[price(9, 0.05, 0.0, noise=m) for m in (0.025, 0.05, 0.1, 0.2, 0.3, 0.5)],
    )
