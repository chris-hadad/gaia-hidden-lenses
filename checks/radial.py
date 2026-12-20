"""Exploratory speed-only comparison after the fixed design. No sky or held trial."""

from fractions import Fraction as Q
from functools import cache


from bounds import require

from bounds import exact, Interval, ONE, SCALE, log_bound

J = Q("2.40482555769577")


@cache
def bessel(t, one=False):
    """Outward power series at a nonnegative rational argument through m=43."""
    half = exact(t / 2)
    term = half if one else ONE
    z = -(half * half)
    ans = term
    for i in range(1, 45):
        term = term * z / exact(i * (i + int(one)))
        if i < 44:
            ans = ans + term
    require(0 <= t <= 9 and 0 <= term.a <= term.b <= 100, "series")
    return ans + Interval(0, term.b)


def segment(lo, hi):
    """Midpoint bounds on cells of width .002 using |J0'|<=1."""
    hits = [bessel(Q(j, 1000)) for j in range(lo + 1, hi, 2)]
    return Interval(
        min(x.a for x in hits) - SCALE // 1000, max(x.b for x in hits) + SCALE // 1000
    )


def arc():
    # Uniform bounds for the high-end loss fraction of a translated circle.
    # Compare the worst cosine with cos(.30 pi) and cos(.52 pi).
    def ratio(t):
        u = Q("3.69")
        return (Q("8.35") ** 2 - t**2 - u * u) / (2 * t * u)

    a, b = ratio(Q("5.6")), ratio(Q("7.7"))
    # cos(.30 pi) = sqrt(10-2sqrt(5))/4. cos(.52 pi) = -sin(.02 pi).
    require(a > 0, "short angle")
    require(Q("2.23") ** 2 < 5 and a * a > (10 - 2 * Q("2.23")) / 16, "short cosine")
    x = Q(314, 5000)
    require(b > -(x - x**3 / 6), "long cosine")
    return [str(a), str(b)]


def prove():
    near = segment(0, 3000)
    middle = segment(4000, 7000)
    positive = segment(5600, 7700)
    require(
        near.a > exact(Q("-.43")).b
        and middle.b < exact(Q(".302")).a
        and positive.a > 0,
        "sign",
    )
    envelopes = []
    for x, v in [(3, ".43"), (7, ".302"), (Q("8.35"), ".282")]:
        s, t = bessel(Q(x)), bessel(Q(x), True)
        cap = (s * s + t * t).sqrt()
        require(cap.b < exact(Q(v)).a, "envelope")
        envelopes.append(cap.pair())
    nearzero = bessel(J)
    main = -bessel(Q("1.15") * J)
    require(max(-nearzero.a, nearzero.b) < SCALE // 10**10, "root")
    require(main.a > exact(Q(".1707")).b and main.b < exact(Q(".171")).a, "main")
    den = Q("1.5")
    k2 = 8 * J**2 / den**2
    require(k2 < Q("4.54") ** 2 and Q("1.15") * 2 * J / den < Q("3.69"), "scale")
    require((5 * J) ** 4 > Q("8.35") ** 4 * Q(5, 3) ** 5 / 3, "cut minimum")
    require(Q("1.15") * J / 3 < Q(".922"), "second factor")
    # Normal-tail loss < 1e-6 using v<.82 and cut>1.89 in v0.
    require(
        Q("1.15") ** 2 / 2 < Q(".82") ** 2 and Q("1.89") ** 4 * 3 < Q("2.5") ** 4,
        "tail gap",
    )
    require(log_bound(Q(20), 20) > 10**6, "Gaussian tail")
    clean = Q(".1707") * (1 - Q(".922") ** 2 / 4) * (1 - Q(".04") ** 2 * k2 / 2) - Q(
        1, 10**6
    )
    require(clean > Q(".132"), "clean lower")
    require(
        Q(".171") * Q(".43") + Q(".564") * Q(".30") < Q(".302")
        and Q(".564") * Q(".52") < Q(".302"),
        "uniform contamination",
    )
    margin = Q(".8") * Q(".132") - Q(".2") * Q(".302")
    level = Q(".0281")
    bounds = []
    for gap, recip in [(level - Q(1, 10**10), 100), (margin - level, 5)]:
        exponent = 12000 * gap**2 / Q("1.43") ** 2
        require(log_bound(exponent, 24) > recip, "Hoeffding")
        bounds.append(str(exponent))
    return dict(
        j=str(J),
        scale=SCALE,
        near=near.pair(),
        middle=middle.pair(),
        positive=positive.pair(),
        upper_norm=envelopes,
        root=nearzero.pair(),
        magnitude=main.pair(),
        arc=arc(),
        clean=str(clean),
        margin=str(margin),
        exponents=bounds,
    )
