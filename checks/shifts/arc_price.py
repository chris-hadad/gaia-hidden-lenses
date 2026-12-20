"""An analytical price for the transverse component of two chords with a common center."""

from decimal import Decimal as D, localcontext
from functools import lru_cache
from math import comb, pi, sqrt, exp, log, factorial, cos, asin, ceil

U = 4.74047
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816")
MIN_DEN = 0.99470
MAX_DEN = 1.00072
INSIDE = 0.99928
OUTSIDE = 1.00072
HIDDEN = 0.2 * MAX_DEN + 0.00142
LENGTH = 0.000173
POWER = 1.15**2
ORDER = 10
PAD = 2.0e-8


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def cosine(j):
    return D(comb(2 * j, j)) / D(4**j)


def polar(n):
    value = PI / 4 if n % 2 else D(1)
    for k in range(2 + n % 2, n + 1, 2):
        value *= D(k) / (k + 1)
    return value


@lru_cache(None)
def average_x(n):
    if n >= 0:
        return sum(
            comb(n, 2 * j) * cosine(j) * D(".81") ** j for j in range(n // 2 + 1)
        )
    m = -n
    if m == 1:
        return 1 / D(".19").sqrt()
    return ((2 * m - 3) * average_x(1 - m) - (m - 2) * average_x(2 - m)) / (
        D(".19") * (m - 1)
    )


@lru_cache(None)
def chord_power(n, r):
    # Mean over the disk's first coordinate z=.9 cos(angle). x=1-z.
    # (0.81-z^2)^n x^(1-r), with disk area weighting.
    c = [D(1)]
    for _ in range(n + 1):
        d = [D(0)] * (len(c) + 2)
        for j, k in enumerate(c):
            d[j] -= D(".19") * k
            d[j + 1] += 2 * k
            d[j + 2] -= k
        c = d
    return 2 * sum(value * average_x(i + 1 - r) for i, value in enumerate(c)) / D(".81")


def moment(r):
    answer = D(0)
    for p in range(r + 1):
        q = r - p
        sky = sum(
            (-1) ** j * comb(q, j) * cosine(p + j) * polar(r + 2 * (p + j))
            for j in range(q + 1)
        )
        orbit = D(0)
        for j in range(q + 1):
            fraction = sum(
                D((-1) ** i * comb(j, i)) / (2 * p + 2 * i + 1) for i in range(j + 1)
            )
            orbit += comb(q, j) * D(".19") ** (q - j) * fraction * chord_power(p + j, r)
        answer += comb(2 * r, 2 * p) * cosine(q) * sky * orbit
    return answer


@lru_cache(None)
def moments():
    with localcontext() as ctx:
        ctx.prec = 75
        items = [moment(k) for k in range(2 * ORDER + 1)]
        check(
            abs(items[0] - 1) < D("1e-50")
            and abs(items[1] - PI * D("4.19") / 64) < D("1e-50"),
            "angular means",
        )
        check(all(x > 0 for x in items), "wrong moment")
        return tuple(float(x) for x in items)


def normalizations():
    width = log(1.5)
    check(
        log(12001.38 / 7998.62) / width < OUTSIDE
        and log(11998.62 / 8001.38) / width > INSIDE,
        "displaced interval",
    )
    check(log((12001.38 * 8001.38) / (11998.62 * 7998.62)) / width < 0.00142, "edges")

    def r(n):
        return ((12000 / 125000) ** n - (8000 / 125000) ** n) / (n * width)

    check(
        12000 / 125000 / 0.1 <= 0.960001
        and sqrt(1 - 0.96**2) >= 0.28
        and 8000 / 1.9 > 3800,
        "mask",
    )
    loss = r(2) / (1 + sqrt(0.19)) + r(4) * 0.19 ** (-1.5) / (2 * 1.28**2)
    check(INSIDE - loss > MIN_DEN, "normalization")
    integral = (asin(0.96) - 0.96 * sqrt(1 - 0.96**2)) / (2 * 0.96**3)
    check(integral < 0.58, "polar integral")
    edge = 0.95 * 0.58 * r(3) * 2 / (sqrt(0.19) * (1 + sqrt(0.19)))
    check(edge < 0.00091, "signed loss allowance")
    return dict(
        upper_axis_loss=loss, quadratic_edge=edge, minimum=MIN_DEN, maximum=MAX_DEN
    )


def noise(h, mas):
    check(5 <= h <= 12 and 0.01 <= mas <= 0.2, "cadence")
    u = sqrt(2) * mas * 0.15 * U / h
    wd = u / sqrt(10)
    dd = u * sqrt(10 / 9)
    rho = (1 + 2 * cos(2 * pi * h / 80)) / 3
    b = 1 / (1 - rho) - 0.9
    check((1 + 2 * cos(2 * pi * h / 40)) / 3 > 0 and b > 0, "response band")
    wide = wd * sqrt(12002) / (2 * pi * U)
    worst = sqrt(wd**2 + b * b * dd**2) * sqrt(12002) / (2 * pi * U)
    # Bound W's difference from the original wide velocity before projection.
    a = 4 * pi * pi * POWER / 7990**2
    speed = sqrt(2 * 4 * pi * pi * POWER / 7990)
    check(
        7998.62 - speed * (3 + 3 * h) > 7990 and a < 1.0e-6 and speed < 0.12,
        "short arc",
    )
    drift = 1.0e-6 * (3 + 1.5 * h) * sqrt(12002) / (2 * pi)
    diff = U * 2.0e-6 * 0.12 / 7990 * (h * h + (3 * h) ** 2) / 24
    return dict(
        interval=h,
        mas=mas,
        unit=wide,
        larger=worst,
        b=b,
        first_velocity_sd=wd,
        difference_sd=dd,
        leakage_sd=b * dd,
        drift=drift,
        tv_per_sqrt_n=diff / (dd * sqrt(2 * pi)),
    )


def constants():
    m = moments()
    return tuple(
        min(OUTSIDE * m[j], HIDDEN * 1.9**j, sqrt(HIDDEN * OUTSIDE * m[2 * j]))
        for j in range(ORDER + 1)
    )


def upper(row, lam):
    # y is the instantaneous component, normalized on the true separation.
    # (|y|+drift)^2 <= (1+z)y^2 + (1+1/z)drift^2.
    z = row["drift"] / sqrt(moments()[1])
    a = (1 + LENGTH) * (1 + z)
    c = (1 + LENGTH) * (1 + 1 / z) * row["drift"] ** 2

    def coefficients(r):
        k = 1 - 2 * lam * r * r
        if k <= 0.0:
            return None
        f = exp(lam * c / k) / sqrt(k)
        t = lam * a / k
        if t > 3.0:
            return None
        s = [f * t**j / factorial(j) for j in range(ORDER + 1)]
        return s, f * exp(t * 1.9) * (t * 1.9) ** (ORDER + 1) / factorial(ORDER + 1)

    g = coefficients(row["unit"])
    p = coefficients(row["larger"])
    if g is None or p is None:
        return None
    base = OUTSIDE * (sum(v * x for v, x in zip(g[0], moments())) - 1 + p[1])
    h = sum((v - w) * t for v, w, t in zip(p[0], g[0], constants()))
    check(base > 0 and h >= 0, "upper tilt")
    return 1 + (base + h) / MIN_DEN + PAD


def lower(row, eta):
    # Lower bound on 1 minus the negative moment. Even Taylor order.
    delta = row["drift"]
    check(
        2 * eta * (1 + LENGTH) * (sqrt(1.9 * POWER) + delta) ** 2 <= 1.0,
        "negative tilt",
    )
    total = sum(
        -((-eta * POWER) ** j) * moments()[j] / factorial(j)
        for j in range(1, ORDER + 1)
    )
    edge = eta * 0.00091 * POWER
    y2 = POWER * moments()[1]
    debit = eta * (LENGTH * y2 + 2 * delta * sqrt(y2))
    return 1 - (INSIDE * total - edge - debit) / MAX_DEN + PAD


@lru_cache(None)
def grid(h, mas):
    row = noise(h, mas)
    pos = []
    for i in range(1, 121):
        lam = i / 200
        value = upper(row, lam)
        if value is not None:
            pos.append((lam, log(value)))
    neg = [
        (i / 1000, log(lower(row, i / 1000))) for i in list(range(5, 200, 5)) + [198]
    ]
    return row, pos, neg


def test(h, mas, n, size=0.01):
    row, pos, neg = grid(h, mas)
    residual = row["tv_per_sqrt_n"] * sqrt(n)
    alpha = size - residual - 4 * PAD
    if alpha <= 0 or not pos:
        return None
    cut, t, a = min(((n * y - log(alpha)) / x, x, y) for x, y in pos)
    miss, s, b = min((n * y + x * cut, x, y) for x, y in neg)
    bound = exp(n * a - t * cut) + residual + PAD
    check(bound < size, "false alarm")
    return dict(
        n=n,
        cut=cut,
        mean=cut / n,
        positive=t,
        negative=s,
        mgf=[exp(a), exp(b)],
        size=bound,
        tv=residual,
        power=max(0.0, 1 - exp(min(0.0, miss)) - residual - PAD),
    )


def supply(n, k, p=0.8):
    if (n, k) == (800, 610) and p == 0.8:
        a = 0
        for i in range(k, n + 1):
            a += comb(n, i) * 4**i
        return a / 5**n
    mu = n * p
    return 0.0 if mu <= k else 1 - exp(-0.5 * (mu - k) ** 2 / mu)


def sufficient(h, mas, alpha=0.01):
    def enough(n):
        r = test(h, mas, n, alpha)
        return r if r and r["power"] >= 0.84 else None

    lo, hi = 0, 610
    while hi < 40000 and not enough(hi):
        lo, hi = hi, hi * 2
    if not enough(hi):
        return None
    while hi > lo + 1:
        m = (lo + hi) // 2
        if enough(m):
            hi = m
        else:
            lo = m
    t = enough(hi)
    a = -log(0.04)
    nn = ceil((hi + a + sqrt(a * a + 2 * hi * a)) / 0.8) + 1
    check(supply(nn, hi) * t["power"] > 0.8, "supply price")
    return dict(geometric=nn, complete=hi, threshold=t)


def evaluate():
    a = normalizations()
    fixed = supply(800, 610)
    check(fixed > 0.9959, "supply")
    rows = []
    for h in range(5, 13):
        for sig in [0.01, 0.02, 0.05, 0.1, 0.2]:
            t = test(h, sig, 610)
            rows.append(
                dict(
                    noise=noise(h, sig),
                    test=t,
                    net=fixed * t["power"] if t else 0.0,
                    sufficient=sufficient(h, sig),
                )
            )
    return dict(
        constants=a,
        angular=moments(),
        hidden=constants(),
        supply=fixed,
        rows=rows,
        replicated=[
            [h, sig, [sufficient(h, sig, x) for x in (0.01, 0.001, 0.0001)]]
            for h, sig in [(6, 0.05), (9, 0.05), (10, 0.05), (6, 0.02)]
        ],
    )
