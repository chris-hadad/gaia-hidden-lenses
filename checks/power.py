"""After the first comparison, enclose the finite-n power without further experiments."""

from fractions import Fraction as Q
from math import factorial

from bounds import require

from bounds import polynomials
from bounds import Interval, SCALE, exact, pi_bounds, plus, product_moments

ONE = exact(1)
ZERO = exact(0)
RHO = Q(42, 100)


def log_bounds(s):
    """-log(1-s) in rational arithmetic, 0<s<=1/2."""
    require(0 < s <= Q(1, 2), "log argument")
    lo = sum(s**j / j for j in range(1, 73))
    return lo, lo + s**73 / (73 * (1 - s))


def log_moments(u):
    # The power series of [-log(1-z)]^j has all positive coefficients.
    a = [Q(1)] + [Q(0)] * 5
    out = [ONE]
    for j in range(1, 5):
        a = [sum((a[n - k] / k for k in range(1, n + 1)), Q(0)) for n in range(6)]
        t = plus(*(exact((-1) ** (j + k) * a[k]) * u[k] for k in range(j, 6)))
        remainder = (
            log_bounds(RHO)[1] ** j - sum(v * RHO**k for k, v in enumerate(a))
        ) / RHO**6
        error = (exact(remainder) * u[6]).b
        require(error > 0, "moment tail")
        out.append(t + Interval(-error, error))
    return out


def phi_at(a):
    """Normal CDF at rational a. Bound e^-t by consecutive Taylor truncations."""
    require(abs(a) < 5, "Z outside series range")
    if a < 0:
        return ONE - phi_at(-a)
    p = (exact(2) * pi_bounds()).sqrt()
    # Odd degree 65 below, even degree 66 above, by signed exponential remainder.
    lower = sum(
        (-1) ** k * a ** (2 * k + 1) / (2**k * factorial(k) * (2 * k + 1))
        for k in range(66)
    )
    upper = lower + a**133 / (2**66 * factorial(66) * 133)
    return exact(Q(1, 2)) + Interval(exact(lower).a, exact(upper).b) / p


def bounds(mu, var, beta, n, start=None):
    lo, hi = log_bounds(Q(1, 2))
    lo5, hi5 = log_bounds(Q(1, 5))
    boundary = exact(2) * Interval(exact(3 * lo + lo5).a, exact(3 * hi + hi5).b)
    z = (exact(n) * mu - boundary) / (exact(n) * var).sqrt()
    normal = Interval(phi_at(Q(z.a, SCALE)).a, phi_at(Q(z.b, SCALE)).b)
    err = (
        exact(Q(33554, 100000))
        * (beta + exact(Q(415, 1000)))
        / exact(start or n).sqrt()
    )
    return dict(
        n=n,
        block_start=start,
        z=z.pair(),
        normal=normal.pair(),
        error=err.b,
        lower=normal.a - err.b,
        upper=normal.b + err.b,
    )


def run():
    m, u = product_moments(16384)
    poly = [[str(x) for x in row] for row in polynomials()]
    x = log_moments(u)
    mu = x[1]
    v = x[2] - mu * mu
    fourth = (
        x[4]
        - exact(4) * mu * x[3]
        + exact(6) * mu * mu * x[2]
        - exact(3) * mu * mu * mu * mu
    )
    require(mu.a > 0 and v.a > 0 and fourth.a > 0, "nondegenerate")
    beta = fourth.sqrt() / v
    rows = [
        bounds(mu, v, beta, n)
        for n in (5200, 5400, 5500, 5600, 5800, 5900, 6000, 6100, 6200, 6400, 8192)
    ]
    # Block endpoints give upper bounds for all earlier members since the normal argument increases.
    blocks = [
        bounds(mu, v, beta, n, start)
        for start, n in [
            (1001, 4000),
            (4001, 5000),
            (5001, 5300),
            (5301, 5400),
            (5401, 5500),
            (5501, 5600),
        ]
    ]
    # Markov applied to the positive product for n <= 1000.
    s = Q(u[1].b, SCALE)
    require((1 + s) ** 1000 < 30, "first block")
    return dict(
        scale=SCALE,
        moments=[r.pair() for r in m],
        u=[r.pair() for r in u],
        polynomials=poly,
        log=[r.pair() for r in x],
        variance=v.pair(),
        fourth=fourth.pair(),
        third_standardized_upper=beta.b,
        fixed=rows,
        blocks=blocks,
        first_thousand_below=0.30,
    )
