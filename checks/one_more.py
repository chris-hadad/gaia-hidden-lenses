"""Whole-interval obstruction to one more perfect radial, transverse or volume distance."""

from analytic import D, dec, ONE, X, BGS, M0, qt, require
from edges import (
    U,
    KK,
    adjusted,
    level,
    pt,
    vol,
    target,
    target_v,
    target_h,
    decreasing_root,
)
from bounds import Box, norm, power, price
from measure import covariance

START = D("1.28")
STOP = D("1.29")


def slope(x, m):
    return (
        Box.around(qt(x), U) * (D("3.6") - D("2.7") * x) / (x**2) + 3 * (M0 - m) * x**2
    )


def start_cap(m, cap):
    # The derivative divided by 3x^2 strictly decreases between 4/3 and 1.51.
    p = decreasing_root(lambda x: slope(x, m) / (3 * x * x), "1.34", "1.51", "2e-13")
    # qT is decreasing along this critical interval, while the shift increases.
    peak = Box(Box.around(qt(p.hi), U).lo, Box.around(qt(p.lo), U).hi) + (M0 - m) * Box(
        p.lo**3, p.hi**3
    )
    q1, q2, q3 = [adjusted(x, m) for x in (START, STOP, X[0])]
    require(
        slope(STOP, m).lo > 0 and q1.hi < q2.lo < q2.hi < q3.lo and peak.hi < cap,
        "template margins",
    )
    return p, peak, q1, q2, q3


def family(m, cap, metrics):
    p, peak, q1, q2, q3 = start_cap(m, cap)
    left = target(ONE, START)

    def endpoints(c):
        result = [vol(left + level(START, BGS, m, c), pt(BGS, m, c))]
        for x in X:
            result.extend([KK * (left + level(START, x, m, c)), KK * pt(x, m, c)])
        return result

    actual = [target_v()]
    for x in X:
        actual.extend([KK * target(ONE, x), KK * Box.around(target_h(x), U)])
    e = []
    for bottom, top, t in zip(endpoints(cap), endpoints(q1), actual, strict=True):
        require(bottom.hi < top.lo, "order of endpoints")
        e.append(max(abs((bottom - t).lo), abs((top - t).hi)))
    limits = {}
    for which in metrics:
        # Block inverses have nonnegative entries, so the elementwise absolute envelope suffices.
        S = covariance(which, True)
        require(
            all(t <= 0 for i, row in enumerate(S) for j, t in enumerate(row) if i != j),
            "inverse signs",
        )
        d = norm(S, e)
        limits[which] = dict(
            upper=d.show(10)[1],
            power_at_most=power(d).show(10)[1],
            necessary_factor=price(d).show(9)[0],
        )
    return dict(
        m=str(m),
        peak_x=p.show(12),
        peak_q=peak.show(12),
        cap=str(cap),
        q28=q1.show(12),
        q29=q2.show(12),
        q51=q3.show(12),
        error_bounds=[Box.exact(v).show(10)[1] for v in e],
        **limits,
    )


def results(metrics):
    return [
        family(dec(m), dec(c), metrics) for m, c in ((".28", ".846"), (".288", ".823"))
    ]
