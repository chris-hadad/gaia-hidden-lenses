"""Velocity, retention and sample prices, plus a changed inner population."""

from math import asin, cos, erf, exp, hypot, log, pi, sin, sqrt
import random

from bounds import require

T = 5.5
CONVERSION = 4.74047
RADIUS = 8000


def speeds(c):
    n = 2 * pi * sqrt(c / RADIUS**3)
    for _ in range(8):
        a = RADIUS / cos(n * T / 2)
        n = 2 * pi * sqrt(c / a**3)
    require(abs(a * cos(n * T / 2) - RADIUS) < 1e-9, "center does not match")
    return (2 * a * sin(n * T / 2) * CONVERSION / T, a * sin(n * T) * CONVERSION / T)


def hit(v, sigma, n=4096):
    """Midpoint quadrature on a full uniform phase, with reflection."""
    total = 0.0
    for i in range(n):
        x = v * cos((i + 0.5) * pi / n)
        total += 1 + erf((x - 0.333) / (sigma * sqrt(2)))
    return total / n


def price(p, q, level=0.01):
    """Build both binomial distributions from n = 0, increasing by one at a time."""
    a, b = [1.0], [1.0]

    def add(arr, x):
        return [
            (1 - x) * left + x * right for left, right in zip(arr + [0.0], [0.0] + arr)
        ]

    best = 0.0
    for n in range(1, 1025):
        a, b = add(a, p), add(b, q)
        size = power = 0.0
        k = n + 1
        while k > 0 and size + a[k - 1] <= level:
            k -= 1
            size += a[k]
            power += b[k]
        if power >= 0.8:
            return n, k, size, power, best
        best = max(best, power)
    raise ValueError("not reached")


def first_record():
    g = 2 * pi * CONVERSION
    f = (2.5 * g / 1.9) ** 2 * asin(sqrt(0.75)) / 8000
    require(
        max(speeds(c)[0] for c in (1, 1.3225)) + 0.04 + 3 * g / sqrt(4000) < 1.9, "disk"
    )
    a = (0.6 * 121) ** (1 / 3)
    q = 0.45
    top = 2 * a * CONVERSION / T * (q / (1 + q) - q**4 / (1 + q**4))
    require(top > 1.94 and 1 / (1 + q) ** 2 > 4 * q**3, "inner speed range")
    return f


def enough(parent, retention, n):
    x0 = exp(parent * log(1 - retention))
    missed = x0
    for k in range(n - 1):
        x0 *= retention * (parent - k) / ((1 - retention) * (k + 1))
        missed += x0
    return 1 - missed


def evaluate():
    v, w = (speeds(c)[1] for c in (1.0, 1.3225))
    rows = {}
    for sd in (0.02, 0.04, 0.08, 0.16):
        p, q = hit(v, sd), hit(w, sd)
        require(
            abs(p - hit(v, sd, 2048)) < 1e-12 and abs(q - hit(w, sd, 2048)) < 1e-12,
            "angle",
        )
        n, k, size, power, prior = price(p, q)
        rows[sd] = dict(p=p, q=q, n=n, k=k, size=size, power=power, best_earlier=prior)
    f = first_record()
    power = rows[0.04]["power"]
    require(
        enough(341, f, 55) * power < 0.8 < enough(342, f, 55) * power, "parent count"
    )
    return dict(short_retention=f, long_speeds=[v, w], prices=rows)


def failure(count=120000):
    """Independent synthetic example at fixed mass ratio, no survey data."""
    rng = random.Random(1459313)
    s, long_speed = speeds(1.0)
    q = 0.05
    speed = (
        2 * (0.6 * 121) ** (1 / 3) * CONVERSION / T * (q / (1 + q) - q**4 / (1 + q**4))
    )
    require(s + speed + 0.04 < 0.83, "should pass the first cut")
    total = total2 = 0.0
    for _ in range(count):
        z = rng.uniform(0, sqrt(0.75))
        theta = rng.uniform(0, 2 * pi)
        r = RADIUS * sqrt(1 - z * z)
        x, y = z * cos(theta), sin(theta)
        p = rng.uniform(0, 2 * pi)
        amp = speed * sqrt(1 - rng.uniform(-1, 1) ** 2)
        a = rng.uniform(0, 2 * pi)
        u = 0.04 * sqrt(rng.random())
        yr = s * x + amp * cos(p) + u * cos(a)
        yt = s * y + amp * sin(p) + u * sin(a)
        zr = long_speed * x + rng.gauss(0, 0.04)
        zt = long_speed * y + rng.gauss(0, 0.04)
        limit = 2.5 * 2 * pi * CONVERSION / sqrt(r)
        val = zt**2 - 0.04**2 - long_speed * long_speed / 2
        if hypot(yr, yt) > 0.43:
            val += (
                2
                * s
                * long_speed
                * (yr * zr + yt * zt)
                / (limit**2 * (1 - (0.43 / limit) ** 4))
            )
        if hypot(zr, zt) > 0.84:
            val = 0.0
        total += val
        total2 += val * val
    mean = total / count
    return mean, sqrt((total2 / count - mean**2) / (count - 1))
