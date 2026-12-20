"""Rigorous scalar-speed overlap and directional separation with arbitrary bad pairs."""

from fractions import Fraction as Q
from functools import cache
from math import comb, isqrt

from bounds import require
from bounds import ONE, SCALE, Interval, exact, log_bound, pi_bounds

B = 10**12
H = 1024
EDGE = 9 * H
PI = 3141592653590
SIGMA = Q(3, 25)
NZ = 64
NY = 192


def fixed(interval):
    tick = interval.a * B // SCALE
    require(
        tick * SCALE <= interval.a * B <= interval.b * B <= (tick + 2) * SCALE,
        "rounding",
    )
    return tick


@cache
def normal_table():
    """At x=i/H, enclose exp(-x^2/2) via a reduced argument and seven squares."""
    bell = []
    c = ONE / (exact(2) * pi_bounds()).sqrt()
    for i in range(EDGE + 1):
        a = exact(Q(i * i, 256 * H * H))
        value = term = ONE
        for j in range(1, 19):
            term = term * (-a) * exact(Q(1, j))
            value = value + term
        w = Interval((value - term).a, value.b)
        require(w.a > 0, "series")
        for _ in range(7):
            w = w * w
        bell.append(fixed(w * c))
    sums = [B * H]
    for first, second in zip(bell, bell[1:]):
        sums.append(sums[-1] + first + second)
    cdf = [t // (2 * H) for t in sums]
    return bell, cdf


def lookup(u, table, end):
    """Value at an argument in units of 10^-12 by linear interpolation."""
    i, w = divmod(u * H, B)
    if i >= EDGE:
        return end
    return table[i] + w * (table[i + 1] - table[i]) // B


@cache
def quadrant(m):
    """Midpoints of the first quadrant of a periodic grid with m nodes."""
    values = []
    require(m % 4 == 0, "quadrants")
    for i in range(m // 4):
        a = pi_bounds() * exact(Q(2 * i + 1, m))
        sq = a * a
        term = s = ONE
        for j in range(1, 17):
            term = term * (-sq) * exact(Q(1, 2 * j * (2 * j - 1)))
            s = s + term
        values.append(fixed(Interval((s - term).a, s.b)))
    return tuple(zip(values, values[::-1]))


def profile(z, d, angle):
    """Ordinary speed with added scalar Gaussian noise. z and d are rationals."""
    bell = normal_table()[0]
    zn, zd = z.numerator, z.denominator
    da, db = d.numerator, d.denominator
    centers = [isqrt((zn * c) ** 2 + (zd * s) ** 2) * da // (db * zd) for c, s in angle]
    result = []
    for j in range(NY + 1):
        x = (j - 36) * B // 80
        result.append(sum(lookup(abs(x - r) * 25 // 3, bell, 0) for r in centers))
    return result


def angle_probability(z, d):
    # Probability of falling inside the fixed ellipse, integrated by a boundary angle.
    bell, cdf = normal_table()

    def cdf_t(x):
        if x < 0:
            return B - lookup(-x, cdf, B)
        return lookup(x, cdf, B)

    angles = quadrant(128)
    total = 0
    zn, zd = z.numerator, z.denominator
    ratio = int(40 * d)
    for a, b in angles:
        for r, s in angles:
            y = ratio * b
            height = 43 * s
            mass = cdf_t((height - y) * 25 // 120) - cdf_t((-height - y) * 25 // 120)
            for sign in (-1, 1):
                x = abs(sign * 43 * r - ratio * a) * 25 * zn // (120 * zd)
                total += s * mass * lookup(x, bell, 0)
    return Q(PI * total, B**4 * len(angles) ** 2 * 2) * Q(43, 40) * z / SIGMA


def triangle(z):
    grid = quadrant(384)
    a = profile(z, Q(1), grid)
    b = profile(z, Q(23, 20), grid)
    w = sum(
        (1 if i in (0, NY) else 2) * abs(u - v) for i, (u, v) in enumerate(zip(a, b))
    )
    # Half L1 times the two trapezoid factors.
    return Q(w, 4 * 80 * B * len(grid)) / SIGMA


def checks():
    require(
        Q(pi_bounds().a, SCALE) > Q("3.141592653589")
        and Q(pi_bounds().b, SCALE) < Q(PI, B),
        "pi",
    )
    # Trapezoid and density interpolation. Constants cover rounding of nodes and weights.
    require(Q(1, 8 * H**2) + Q(1, 10**8) < Q(2, 10**7), "density")
    require(Q(10, 8 * H**2) + Q(1, 10**8) < Q(13, 10**7), "cdf")
    # Periodic integration of the clean acceptance probabilities.
    require(Q(202, 1000) > Q(1, 5) + Q(1, 5) ** 3 / 6 / (1 - Q(1, 5) ** 2 / 20), "sinh")
    require(Q(1021, 1000) > 1 + Q(1, 5) ** 2 / 2 / (1 - Q(1, 5) ** 2 / 12), "cosh")
    require((Q("1.15") * Q(".202")) ** 2 / (2 * SIGMA**2) < 2, "complex arguments")
    # Includes the pi factor for integration of the boundary angle.
    require(2 * 500 / (log_bound(Q(128, 5), 50) - 1) < Q(1, 10**8), "periodic accuracy")
    # z grid, density and angle errors, using the ceilings in the proof.
    step = Q(2, 5) / NZ
    ec = Q(49, 12) * step**2 + 2 * Q(1, 10**8) + Q(1, 20000)
    require(ec < Q(".00022"), "direction total")
    ev = (
        Q(221, 24) * (Q(22, 7) / 192) ** 2
        + Q(212, 12) * step**2
        + Q(139, 8 * 80**2)
        + Q(1, 100000)
    )
    require(ev < Q(".006"), "speed total")
    return ec, ev


def binomial(n, p, k):
    a, b = p.numerator, p.denominator
    num = sum(comb(n, j) * a**j * (b - a) ** (n - j) for j in range(k, n + 1))
    return Q(num, b**n)


def prove(conditional=False):
    ec, ev = checks()
    averages = [Q(0), Q(0), Q(0)]
    grid = []
    intervals = 32 if conditional else NZ
    for i in range(intervals + 1):
        if conditional:
            z = Q(1, 2) + Q(i, 10 * intervals)
            require(
                Q(1, 10 * intervals) ** 2 / 8 <= (Q(2, 5) / NZ) ** 2 / 12,
                "uniform error",
            )
        else:
            z = Q(7, 20) + Q(2, 5) * Q(i, NZ)
        part = (
            1 - angle_probability(z, Q(1)),
            1 - angle_probability(z, Q(23, 20)),
            triangle(z),
        )
        grid.append(part[2])
        for j in range(3):
            averages[j] += part[j] * (1 if i in (0, intervals) else 2) / (2 * intervals)
    p, q, r = averages
    if conditional:
        r = max(grid)
    require(
        p + ec < Q(".361") and q - ec > Q(".700") and r + ev < Q(".25"), "separation"
    )
    worst0 = Q(1, 5) + Q(4, 5) * Q(".361")
    worst1 = Q(4, 5) * Q(".700")
    alpha = binomial(500, worst0, 271)
    power = binomial(500, worst1, 271)
    require(alpha < Q(".00977") and power > Q(".804"), "power")
    return dict(
        p=float(p),
        q=float(q),
        upper_tv_grid=float(r),
        angle_error=float(ec),
        tv_extra=float(ev),
        upper_tv=float(r + ev),
        max_false=float(alpha),
        min_power=float(power),
        gate=[500, 271],
        conditional=conditional,
        grid=[intervals, NY, 384, 128, H],
        max_null=float(worst0),
        min_alt=float(worst1),
    )
