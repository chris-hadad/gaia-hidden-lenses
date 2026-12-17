"""How fast must a decreasing component change to copy the whole ideal experiment?"""

from math import ceil
from functools import lru_cache


from analytic import D, ONE, M0, BGS, X, RULE, qt, base, require
from bounds import Box, norm, power
from edges import (
    adjusted,
    level,
    pt,
    vol,
    target,
    target_v,
    KK,
    volume_level,
    decreasing_root,
)
from measure import covariance

PAD = D("1e-22")
CUTS = (
    (12, "5.92129", ".30633500889", "5.92131", ".306335009"),
    (13, "18.8810", ".3088764320", "18.8811", ".308876433"),
)


def pw(x, beta):
    return (beta * x.ln()).exp()


@lru_cache(maxsize=300)
def ramp(a, b, m, y, u, beta):
    """Integral for q(x)=u(y/x)^beta. Tighter panels than for a constant."""
    require(
        0 < beta <= 19 and 1 <= a <= b <= X[-1] and D(".30") <= m <= D(".31") and u > 0,
        "ramp",
    )
    n = ceil((b - a) * 200)
    if not n:
        return Box.exact(0)
    step = (b - a) / n
    acc = D(0)
    for i in range(n):
        for t, w in RULE:
            x = a + step * (i + (1 + t) / 2)
            acc += w / (base(x, m) + u * pw(y / x, beta)).sqrt()
    return Box.around(step * acc, PAD)


def edge(a, b, m, upper, lower, beta, fast):
    """fast = early drop gives the largest attainable integral."""
    require(upper.lo > lower.hi and upper.hi < lower.lo * pw(b / a, beta) - PAD, "drop")

    def do(c, d):
        if fast:
            j = a * pw(c / d, 1 / beta)
            return ramp(a, j, m, a, c, beta) + level(j, b, m, d)
        j = b * pw(d / c, 1 / beta)
        return level(a, j, m, c) + ramp(j, b, m, b, d, beta)

    return Box(do(upper.hi, lower.hi).lo, do(upper.lo, lower.lo).hi)


def early(m, beta):
    u, v = volume_level(m), adjusted(X[0], m)
    return (
        level(ONE, BGS, m, u) + edge(BGS, X[0], m, u, v, beta, True) - target(ONE, X[0])
    )


def late(m, beta):
    a, b = X[-2:]
    return edge(a, b, m, adjusted(a, m), adjusted(b, m), beta, False) - target(a, b)


def feasible(count, m, k):
    margins = []
    for a, b in zip((BGS if count == 13 else ONE,) + X, X):
        d = adjusted(b, m)
        if a == ONE:
            lo = ramp(a, b, m, b, d.hi, k)
            # For this lower integral take the smaller endpoint density for an upper enclosure.
            lo = Box(lo.lo, ramp(a, b, m, b, d.lo, k).hi)
            hi = level(a, b, m, d)
            t = target(ONE, b)
        else:
            u = adjusted(a, m) if a != BGS else volume_level(m)
            t = target(a, b) if a != BGS else target(ONE, b) - level(ONE, a, m, u)
            lo = edge(a, b, m, u, d, k, False)
            hi = edge(a, b, m, u, d, k, True)
        low = t - lo
        high = hi - t
        require(low.lo > 0 and high.lo > 0 and d.lo > 0, "interior")
        margins.append(
            dict(cell=[str(a), str(b)], above_min=low.show(15), below_max=high.show(15))
        )
    return margins


def monotonicity(count, m, k):
    a, b = X[-2:]
    v, u = adjusted(a, m), adjusted(b, m)
    cap = D("2.64" if count == 12 else "2.75")
    require(u.hi / v.lo < pw(cap / b, k) - PAD, "switch")
    power_min = 5 if count == 12 else 18
    require(k >= power_min and D(".3") < m < D(".31"), "slope")
    # Bound twice dF_min/dm. Use h^3 < 1/9 at the left and > 1/52 at the right.
    require(
        base(a, D(".30")) ** 3 > 81 and base(b, D(".31")) + v.hi < 13, "height bracket"
    )
    loss = (cap - a) * (cap**3 - a**3) / 9
    gain = (3 - cap) * (b**3 * ((b / 3) ** power_min - 1)) / 52
    require(gain - loss > D(".05"), "last derivative")
    record = dict(
        switch_before=str(cap),
        last_derivative_twice_above=str((gain - loss) - D("1e-10")),
    )
    if count == 13:
        left = D(".3088688")
        require(
            m > left
            and D(".751") < volume_level(m).lo < volume_level(left).hi < D(".752")
            and D(".744") < adjusted(X[0], m).lo < adjusted(X[0], left).hi < D(".746"),
            "prefix levels",
        )
        require(
            (BGS + D(".001")) ** 18 * D(".744") > D(".752") * BGS**18, "early length"
        )
        require(
            base(BGS, m) + D(".752") < D("1.5") and base(BGS, left) + D(".744") > 1,
            "early H",
        )
        require(level(ONE, BGS, m, D(".752")).lo > D(".265"), "initial integral")
        require(base(D("1.4"), m) + D(".746") < D(2), "right H")
    return record


def bounds(count, k0, m0, k1, m1):
    k0, m0, k1, m1 = map(D, (k0, m0, k1, m1))
    proof = monotonicity(count, m0, k0)
    if count == 13:
        first = early(m0, k0)
    else:
        first = level(ONE, X[0], m0, adjusted(X[0], m0)) - target(ONE, X[0])
    last = late(m0, k0)
    require(first.hi < 0 < last.lo, "exclusion")
    margins = feasible(count, m1, k1)
    return dict(
        rows=count,
        slope=[str(k0), str(k1)],
        split=str(m0),
        witness_m=str(m1),
        lower_prefix=first.show(16),
        lower_last=last.show(16),
        sufficiency=margins,
        check=proof,
        limiting_w=(-1 - Box(k0, k1) / 3).show(8),
    )


def gentle(metric):
    c = D(".7672")
    x0 = decreasing_root(lambda x: Box.around(qt(x)) - c, "1.51", "1.70")
    prefix = level(ONE, X[0], M0, c)
    # Clip the target on its decreasing branch. Enclose the join by endpoints.
    offset = Box(level(ONE, x0.lo, M0, c).lo, level(ONE, x0.hi, M0, c).hi) - Box(
        target(ONE, x0.lo).lo, target(ONE, x0.hi).hi
    )
    d = [
        vol(level(ONE, BGS, M0, c), pt(BGS, M0, c)) - target_v(),
        KK * (prefix - target(ONE, X[0])),
        KK * (pt(X[0], M0, c) - pt(X[0], M0, adjusted(X[0], M0))),
    ]
    d += [KK * offset, Box.exact(0)] * 5
    radius = norm(covariance(metric, True), d)
    # A log smoothing of radius 1e-10 can change h by at most 4e-10.
    # Only the five post-join transverse values move. No radial node is in the transition.
    perturbed = radius + norm(
        covariance(metric, True),
        [D(0)] * 3
        + [
            KK * (z - 1) * D("4e-10") if i == 0 else D(0) for z in X[1:] for i in (0, 1)
        ],
    )
    if metric == "release":
        require(power(perturbed).hi < D(".06565"), "smooth margin")
    return dict(
        m=".30",
        plateau=str(c),
        through=x0.show(12),
        distance=radius.show(10),
        smooth_upper=perturbed.show(10)[1],
        smooth_power_cap=power(perturbed).show(10)[1],
        power_cap=power(radius).show(10)[1],
        max_log_slope=str(D("2.7") - D("3.6") / D("3.4")),
    )
