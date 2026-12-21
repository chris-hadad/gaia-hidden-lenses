"""Outward inputs and the shorter comparisons. Run from the study tree."""

from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "checks"))
import orbit_enclosure as o
from three_orbits import check, STATES, DAYS

BOX = o.Box
S = o.S
A = (-56, -54, -52, -48, -46)
B = (2, 4, -2, 6)
PILOT = (-56, -54, 2)
EIGHT = (-56, -54, -52, -48, -2, 2, 4, 6)


def series(q, alternating):
    z = F(1, q)
    n = 60
    v = sum(
        ((-1 if alternating else 1) ** j) * z ** (2 * j + 1) / (2 * j + 1)
        for j in range(n)
    )
    e = z ** (2 * n + 1) / (1 - z * z)
    return v, e


def enclosure(pair):
    v, e = pair
    return BOX((v - e) * S // 1, -(-(v + e) * S // 1))


def log_twenty():
    """Machin formula, then log 2 and log(5/4) by the atanh series."""
    u, v = series(5, True)
    w, x = series(239, True)
    check(
        o.PI.lo
        < S * (16 * (u - v) - 4 * (w + x))
        < S * (16 * (u + v) - 4 * (w - x))
        < o.PI.hi,
        "pi",
    )
    u, v = series(3, False)
    check(o.LN2.lo < 2 * S * (u - v) < 2 * S * (u + v) < o.LN2.hi, "log two")
    return 4 * o.LN2 + 2 * enclosure(series(9, False))


def decimal_root():
    # 10^(-1/250), the flux multiplier for 0.01 mag.
    low, h = 0, S
    while h - low > 1:
        m = (low + h) // 2
        if 10 * m**250 < S**250:
            low = m
        else:
            h = m
    return BOX(low, h)


def dataset():
    """Never round the Gram matrices or shifted means to floating point."""
    check(len(set(DAYS)) == len(DAYS) == 43 and set(A + B).issubset(DAYS), "dates")
    bodies = [o.Body(p) for p in STATES]
    loc = [u.observation(BOX(365)) for u in bodies]
    dist = [o.norm(o.sub(u, v)) for u, v in [(loc[0], loc[1]), (loc[1], loc[2])]]
    check(dist[0].lo > 2099 * S // 100 and dist[1].hi < S // 10**6, "destinations")
    flux = o.scale_factor()
    check(flux.hi < 65 * S // 10, "flux ceiling")
    for body in bodies:
        check(
            body.r0.lo > 40 * S and o.norm(body.v).hi < 4 * S // 1000, "physical bounds"
        )
        sight = o.sub(body.r, [BOX(1), BOX(0), BOX(0)])
        frame = o.basis()
        check(
            o.dot(frame[0], sight).lo > 39 * S
            and o.norm([o.dot(axis, sight) for axis in frame[1:]]).hi < S // 100,
            "initial projection",
        )
        family(body)
    delta = decimal_root() - 1
    gram = {}
    change = {"dim": {}, "early": {}}
    signs = []
    for d in DAYS:
        h = [o.stamp(u, d) for u in bodies]
        k = sorted(set().union(*h))

        def pixels(frame):
            return [flux * frame.get(key, BOX(0)) for key in k]

        ref, u, v = map(pixels, h)
        a, b = o.sub(u, ref), o.sub(v, ref)
        gram[d] = o.dot(a, a), o.dot(b, b), o.dot(a, b)
        if d in A + B:
            for normal, vector in [
                (a, [-t for t in ref]),
                (b, [-t for t in ref]),
                (a, u),
                (b, v),
                (o.sub(a, b), u),
                (o.sub(b, a), v),
            ]:
                signed = o.dot(normal, vector)
                signs.append(signed)
                check(1000 * signed.lo > 6 * o.norm(normal).hi, "normalized sign")
            bright = []
            early = []
            for body, m in zip(bodies, (ref, u, v), strict=True):
                # Only nominal support contributes to these projections.
                moved = pixels(o.stamp(body, BOX(d) - BOX(15) / 86400))
                bright.append([delta * o.dot(q, m) for q in (a, b)])
                early.append([o.dot(q, o.sub(moved, m)) for q in (a, b)])
            change["dim"][d] = bright
            change["early"][d] = early
    check(len(signs) == 54 and min(x.lo for x in signs) > 17 * S // 100000, "signs")
    return gram, change, loc


def family(body):
    """Enclose a box containing the Euclidean balls used for each state."""
    r = [x.guard(30) for x in body.r]
    v = [x.guard(28) for x in body.v]
    h = [r[j] * v[k] - r[k] * v[j] for j, k in [(1, 2), (2, 0), (0, 1)]]
    radius = o.norm(r)
    inv = 2 / radius - o.dot(v, v) / (o.K * o.K)
    e = (1 - inv * o.dot(h, h) / (o.K * o.K)).root()
    check(
        40 * S < radius.lo < radius.hi < 41 * S
        and inv.lo > 0
        and e.hi < S // 4
        and (2 * h[2]).lo > o.norm(h).hi
        and ((1 - e) / inv).lo > 37 * S,
        "nearby ellipses",
    )


def phi(x):
    """Positive argument or negative argument, using a direct series."""
    a = -x * x / 2
    check(a.lo >= -15 * S, "density range")
    p = BOX(1)
    b = p
    for j in range(1, 131):
        p = p * a / j
        b += p
    check(15**131 * S < factorial(131), "exponential tail")
    return b.guard(0) / (2 * o.PI).root()


def tangent(t):
    log = log_twenty()
    z = t.root() / 2 - log / t.root()
    slope = phi(z) / (4 * t.root())
    intercept = (o.cdf(z) - 20 * o.cdf(z - t.root())) / 2 - slope * t
    check((t + 2).lo > (2 * (1 + log**2).root()).hi and intercept.lo > 0, "support")
    return slope, intercept


def shorter(g):
    a, b = tangent(BOX("10.3"))
    c, d = tangent(BOX("12.3"))
    lo, hi = BOX("12.33"), BOX("22.33")
    gap = {day: x + y - 2 * z for day, (x, y, z) in g.items()}
    low = sum(sorted(u.lo for u in gap.values())[:7])
    high = sum(sorted(u.hi for u in gap.values())[-7:])
    check(lo.hi < low and high < hi.lo, "chord")
    slope = (o.cdf(-hi.root() / 2) - o.cdf(-lo.root() / 2)) / (hi - lo)
    intercept = o.cdf(-lo.root() / 2) - slope * lo
    bounds = [(a * x + c * y + slope * gap[t]).hi for t, (x, y, z) in g.items()]
    seven = (
        BOX(".1")
        + b
        + d
        + intercept
        + BOX(sum(sorted(bounds)[-7:]), sum(sorted(bounds)[-7:]))
    )
    check(seven.hi < 790243 * S // 1000000, "fixed upper bound")
    check(b.lo > 632 * S // 10000 and d.lo > 1288 * S // 10000, "positive intercepts")

    def total(days, i):
        return sum(g[t][i] for t in days)

    eight = [total(EIGHT, i).root() for i in range(2)]
    fixed = [o.cdf(x - BOX(z)) for x, z in zip(eight, ("2.53", "2.67"), strict=True)]
    size = o.cdf(BOX("-2.53")) + o.cdf(BOX("-2.67"))
    check(
        size.hi < 95 * S // 10000 and min(q.lo for q in fixed) > 8229 * S // 10000,
        "fixed witness",
    )
    u, v, w = (total(PILOT, j) for j in range(3))
    norm = (u + v - 2 * w).root()
    signs = ((u - w) / norm, (v - w) / norm)
    six = [total(PILOT + dates, i).root() for i, dates in enumerate([A[2:], B[1:]])]
    check(all(y.lo > x.hi > 0 for x, y in zip(signs, six, strict=True)), "dependence")
    power = [
        o.cdf(x - BOX(t)) * o.cdf(y - BOX("2.58"))
        for x, y, t in zip(signs, six, (".68", "-.68"), strict=True)
    ]
    for q, bound in zip(
        eight + list(signs) + six,
        ("3.4565", "3.6260", "2.0551", ".9424", "3.7434", "3.6093"),
        strict=True,
    ):
        check(q.lo > BOX(bound).hi, "reported shift")
    for dates, pair in [
        (DAYS[:4] + DAYS[-4:], ("4.306", ".708")),
        ((-6, -4, -2, 2, 4, 6, 8, 12), (".120", "5.037")),
    ]:
        for i, target in enumerate(pair):
            check(
                total(dates, i).root().includes(target, ".0005"), "comparison windows"
            )
    check(
        (2 * o.cdf(BOX("-2.58"))).hi < 989 * S // 100000
        and min(q.lo for q in power) > 8034 * S // 10000,
        "six",
    )
    return dict(
        seven=seven,
        eight=eight,
        fixed_power=fixed,
        size=size,
        pilot=signs,
        six=six,
        six_power=power,
        lines=(a, b, c, d, slope, intercept),
        range=(BOX(low, low), BOX(high, high)),
    )


def constants():
    check(prod(range(1, 24, 2)) * 10**34 < 2 * 8**25 * factorial(25), "pixel CDF")
    check(4**61 * S < factorial(61) and S < 128**20 * factorial(20), "function tails")
    log_twenty()
    check(len(set(A + B)) == 9 and set(EIGHT) <= set(A + B), "distinct nights")
    k = F(1720209895, 10**11)
    c = F(173)
    v = F(41, 10000)
    check(2 * k * k / 37 < v * v and o.C.lo > c * S, "physical scales")
    check(366 * v + F(2001, 1000) + F(1, 100) < F(352, 100), "transverse")
    check((1 + (F(352, 3500)) ** 2) * 206265**2 < (6100 * 35) ** 2, "projection")
    for t, den in [(61, 10000), (366, F(10000, 3))]:
        bound = (F(1, 10**8) + t * F(1, 10**10)) / (1 - k * k * t * t / 37**3)
        check(
            6100 * (bound + v / c * F(1, 10**8)) / (1 - v / c) < 1 / F(den),
            "angle shift",
        )
    check((4 * o.cdf(-BOX("5.9") / o.WIDTH)).hi * 10**10 < S, "edge loss")
    check(8 * 14**2 < 40**2, "top eight")


if __name__ == "__main__":
    constants()
    g, shifts, loc = dataset()
    print("destinations", [[float(v) for v in u] for u in loc])
    for name, data in shorter(g).items():
        print(name, float(data) if isinstance(data, BOX) else [float(x) for x in data])
