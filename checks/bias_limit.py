"""Sharp uniform per-knot bias price for a copy at every acoustic mean."""

from analytic import D, X, M0, ONE, BGS, qt, require
from bounds import Box
from candles import E, MAG, ln
from edges import adjusted, target, target_v, level, pt, vol


def bracket(fn, center, radius):
    left, right = D(center) - D(radius), D(center) + D(radius)
    require(fn(left).lo > 0 and fn(right).hi < 0, "implicit root")
    return Box(left, right)


def critical(z):
    require(
        len(z) == 22
        and z[0] == D(".05")
        and z[13] == D(".7000000000000001")
        and ONE + z[-1] < X[-1],
        "critical nodes",
    )
    m = E(M0) + Box.around(qt(X[-1])) / X[-1] ** 3
    require(D(".30914") < m.lo < m.hi < D(".30915"), "matter endpoint")

    def F(left, right, c):
        t = E(c)
        require(t.lo >= 0, "nonnegative endpoint")
        return Box(level(left, right, m.hi, t.hi).lo, level(left, right, m.lo, t.lo).hi)

    def volume(c):
        heights = Box(pt(BGS, m.hi, c).lo, pt(BGS, m.lo, c).hi)
        return vol(F(ONE, BGS, c), heights) - target_v()

    first = bracket(volume, ".750806400141395205", "1e-16")
    pre = F(ONE, BGS, first)
    middle = bracket(
        lambda c: pre + F(BGS, X[0], c) - target(ONE, X[0]),
        ".7448285683189938",
        "1e-15",
    )
    nodes = [Box(adjusted(x, m.hi).lo, adjusted(x, m.lo).hi) for x in X[:-1]] + [E(0)]
    require(
        first.lo > middle.hi
        and middle.lo > nodes[0].hi
        and all(s.lo > t.hi for s, t in zip(nodes, nodes[1:])),
        "decreasing levels",
    )
    for i, (x, y) in enumerate(zip(X, X[1:])):
        require(
            F(x, y, nodes[i]).hi < target(x, y).lo
            and target(x, y).hi < F(x, y, nodes[i + 1]).lo,
            "interior switch",
        )
    err = []

    def gap(x):
        if x <= BGS:
            return F(ONE, x, first)
        if x < X[0]:
            return pre + F(BGS, x, middle)
        j = next(i for i in range(5) if X[i] < x < X[i + 1])
        low = target(ONE, X[j]) + F(X[j], x, nodes[j])
        high = target(ONE, X[j + 1]) - F(x, X[j + 1], nodes[j + 1])
        if j == 0 and x == ONE + z[13]:
            require(high.lo > low.hi, "right bound active")
        return Box(max(low.lo, high.lo), max(low.hi, high.hi))

    for t in z:
        x = ONE + t
        err.append(MAG * ln(gap(x) / target(ONE, x)))
    require(
        all(err[0].hi < v.lo for v in err[1:])
        and all(err[13].lo > v.hi for i, v in enumerate(err) if i != 13),
        "claimed extrema",
    )
    price = (err[13] - err[0]) / 4
    return dict(
        m=m.show(14),
        q1=first.show(10),
        q2=middle.show(10),
        min_at=1,
        max_at=14,
        mag=[v.show(11) for v in err],
        cap_each_side=price.show(10),
    )
