"""A two-rival upper bound valid for either sign of the angle between the mean shifts."""

from analytic import D, require, ZERO, ONE
from bounds import Box, ip
from candles import E, exp, ln

ROOT_INV = Box.around(
    D(".39894228040143267793994605993438186847585863116493"), D("1e-48")
)


def phi(x):
    return ROOT_INV * exp(-E(x).square() / 2)


def cdf_at(t):
    # Positive series for exp(t^2/2) times the centered normal integral.
    if abs(t) > 9:
        return Box.around(ONE if t > 0 else ZERO, D("1.2e-19"))
    part = total = t
    for k in range(1, 181):
        part *= t * t / (2 * k + 1)
        total += part
        if abs(part) < D("1e-38") and 2 * k > 2 * t * t:
            break
    return E(".5") + phi(t) * Box.around(total, max(ONE, abs(total)) * D("1e-26"))


def cdf(v):
    return Box(cdf_at(v.lo).lo, cdf_at(v.hi).hi)


def geometry(law, rows):
    require(
        len(rows) == 2
        and rows[0]["up"]
        and not rows[1]["up"]
        and law.bias == "none"
        and not law.eps
        and law.offset,
        "one common unbiased target",
    )
    # Each null has its own permissible intercept. The target intercept is always zero.
    (d1, x, p, _), (d2, y, q, _) = [law.projected(law.residual(r)) for r in rows]
    cross = ip(x, q)
    check = ip(y, p)
    require(cross.lo <= check.hi and check.lo <= cross.hi, "inner product")
    length = (d1.square() + d2.square() - 2 * cross).sqrt()
    u = (d1.square() - cross) / length
    v = (d2.square() - cross) / length
    h = (d1.square() - u.square()).sqrt()
    return d1, d2, cross / (d1 * d2), u, v, h


def dual(law, rows, weights, n=1024):
    l1, l2 = map(D, weights)
    require(
        l1 > 0 and l2 > 0 and n >= 32 and n % 2 == 0,
        "nonnegative likelihood multipliers",
    )
    d1, d2, rho, u, v, h = geometry(law, rows)
    # In the two principal coordinates the two null means are (u,h),(-v,h).
    require(
        0 < u.lo <= u.hi < 4
        and 0 < v.lo <= v.hi < 4
        and u.hi + v.hi < 6
        and h.lo > D(".3"),
        "derivative bounds",
    )

    def integrand(z):
        g = l1 * exp(u * z - u.square() / 2) + l2 * exp(-v * z - v.square() / 2)
        b = h / 2 - ln(g) / h
        val = cdf(b) - g * cdf(b - h)
        return val * phi(z)

    width = E(14) / n
    # Fourth derivative from the conditional likelihood. Composite Simpson and both normal tails.
    bound = 5000 if h.lo > 1 else 20000
    err = (E(14) * bound / 180) * width.square().square()
    val = E(0)
    for j in range(n + 1):
        factor = 1 if j == 0 or j == n else (4 if j % 2 else 2)
        val += factor * integrand(-7 + j * width)
    val = val * width / 3 + D(".05") * (l1 + l2)
    upper = (val + err + D("2.7e-12")).hi
    lower = (val - err).lo
    return dict(
        distances=[d1.show(9), d2.show(9)],
        rho=rho.show(9),
        coordinates=[t.show(9) for t in (u, v, h)],
        intervals=n,
        remainder=err.show(10)[1],
        dual=Box(lower, upper).show(9),
    )
