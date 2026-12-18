"""A common conditional angle on a wide band. All inequalities use integer or rational checks."""

from fractions import Fraction as Q
from math import isqrt, factorial
import json

UNIT = Q("299792.458") / 70
R = Q(".00009")
L = Q("3.4")
X = Q("3.33")
B = 11
D = 1061
S = 1091
CENTER = Q(".02244")
EPS = 10**12
SD = Q(".532")
M0 = Q(".30")


def check(cond, reason):
    if not cond:
        raise ValueError(reason)


def sqrt_box(v):
    k = isqrt((v.numerator * EPS**2) // v.denominator)
    return Q(k, EPS), Q(k + 1, EPS)


def root_box(v, n):
    # A floating proposal is convenient. Integer comparisons alone decide the enclosure.
    k = int(float(v) ** (1 / n) * EPS)
    right = v.numerator * EPS**n
    while v.denominator * k**n > right:
        k -= 1
    while v.denominator * (k + 1) ** n <= right:
        k += 1
    check(
        k >= 0 and v.denominator * k**n <= right < v.denominator * (k + 1) ** n, "root"
    )
    return Q(k, EPS), Q(k + 1, EPS)


def density(x):
    # exp(y) lies between the through-17 sum and that sum plus twice term 18.
    y = Q("3.6") * (1 - 1 / x)
    check(0 <= y <= 3, "exp range")
    a, b = y.numerator, y.denominator
    v = 1
    for i in range(1, 18):
        v = v * i * b + a**i
    term = Q(v, factorial(17) * b**17)
    hi = term + 2 * y**18 / factorial(18)
    r, s = root_box(x**27, 10)
    return Q(".69991") * term / s, Q(".69991") * hi / r


def anchor(n=2048):
    # Bracket A and q separately, splitting exactly at the peak.
    total = [Q(0), Q(0)]
    for left, right in ((Q(1), Q(4, 3)), (Q(4, 3), X)):
        width = (right - left) / n
        old = density(left)
        for i in range(n):
            u = left + i * width
            v = u + width
            nxt = density(v)
            a = M0 * u**3 + R * u**4 + min(old[0], nxt[0])
            b = M0 * v**3 + R * v**4 + max(old[1], nxt[1])
            total[0] += width * sqrt_box(1 / b)[0]
            total[1] += width * sqrt_box(1 / a)[1]
            old = nxt
    return total


def radiation():
    a, b = root_box(Q(4, 11) ** 4, 3)

    def photons(v):
        return Q(".49") * R / (1 + Q(7, 8) * v * Q("3.044"))

    return photons(b), photons(a)


def acoustic(m, b, left, right, n=4096):
    g0, g1 = radiation()
    width = (right - left) / n

    def kernel(a, g, e):
        return 1 / (3 * (R + m * a + e * a**4) * (1 + 3 * b * a / (4 * g)))

    # The integrand bounds are decreasing even when the actual tail varies.
    low = high = Q(0)
    for i in range(n):
        low += sqrt_box(kernel(left + (i + 1) * width, g0, 2))[0]
        high += sqrt_box(kernel(left + i * width, g1, 0))[1]
    return UNIT * low * width, UNIT * high * width


def radii(law, m, b):
    if law == "scaled":
        a, c = root_box((m / M0) ** 23 * (b / CENTER) ** 13, 100)
        return (147 / c, 147 / a), (Q(10000, 102),) * 2
    check(law == "integrated", "law")
    a, c = acoustic(m, b, Q(0), Q(1, S))
    h, k = acoustic(m, b, Q(1, S), Q(1, D), 128)
    return (a + h, c + k), (a, c, h, k)


def no_residual(m, start, stop):
    a, b = sqrt_box(R + m / start)
    c, d = sqrt_box(R + m / stop)
    return 2 * (a - d) / m, 2 * (b - c) / m


def regression():
    # Covariance in bc, baryon, angle order. No observed centers.
    u, v, w = map(Q, ("1221.7", "-42.219", "9.896"))
    s, t = map(Q, ("-79.866", "4.1749"))
    det = u * w - v**2
    a = (w * s - v * t) / det
    b = (u * t - v * s) / det
    variance = (Q("44.434") - s * a - t * b) / 10**9
    radius = abs(a) * Q(".49") * Q(".02") + abs(b) * Q(".00256")
    check(
        det > 0 and 0 < variance < Q(".000198") ** 2 and radius < Q(".00102"),
        "regression",
    )
    return radius, sqrt_box(variance)[1]


def noise_checks():
    # Printed paper uncertainties only. The full replay checks the two spectral
    # and marginal bounds against the supplied release covariance as well.
    paper = (
        (".167", ".425", "-.459"),
        (".177", ".330", "-.404"),
        (".152", ".193", "-.416"),
        (".318", ".221", "-.434"),
        (".760", ".516", "-.500"),
        (".531", ".101", "-.431"),
    )
    floor = Q(".001")
    check(Q(".075") ** 2 > floor, "volume")
    for j, row in enumerate(paper):
        x, y, r = map(Q, row)
        a, b, c = x * x, y * y, r * x * y
        check(a > floor and (a - floor) * (b - floor) > c * c, "pair")
        if j == 5:
            check(a < SD**2, "last transverse error")
    return True


def margins(law, n=18):
    lo, hi = Q(".28"), Q(".31")
    low_edge, high_edge = Q(".020"), Q(".025")
    (_, rdmax), small = radii(law, lo, low_edge)
    (rdmin, _), large = radii(law, hi, high_edge)
    (r0, r1), _ = radii(law, M0, CENTER)
    p, q = anchor()
    if law == "integrated":
        eta0 = 100 * large[0] / (large[0] + small[3])
        eta1 = 100 * small[1] / (small[1] + large[2])
        intercept = Q("1.219")
    else:
        eta0, eta1 = small
        intercept = Q("1.238")
    k0, k1 = UNIT / rdmax, UNIT / rdmin
    a, b = UNIT * p / r1, UNIT * q / r0
    # Replacing q by zero bounds the inaccessible pieces above. From B to S
    # the cap costs at most 1 / A(B) relatively by convexity of inverse square root.
    delta = no_residual(lo, X, L)[1]
    out = no_residual(lo, B, S)[1]
    full = no_residual(hi, L, B)[0] + no_residual(hi, B, S)[0] * (1 - 1 / (hi * B**3))
    base_left = b + n * SD + k1 * (delta + out)
    base_right = a - n * SD + k0 * full
    low, high = regression()
    room = low + n * high
    lower = eta0 / (intercept + room)
    upper = eta1 / (intercept - room)
    check(lower > base_left + Q(".3") and upper < base_right - Q(".3"), "common angle")
    check(rdmin > 139 and rdmax < 153 and eta0 > 97 and eta1 < 99, "ruler box")
    check(
        UNIT / 139 < 31
        and (2 * 31 * (1 - 1 / sqrt_box(X)[1])) ** 2 < 55**2 * M0
        and (31 * Q(".295")) ** 2 < 55**2 * M0
        and 31**2 < (55**2 * M0) * Q("1.510") ** 3,
        "target late ratios",
    )
    # Sanity check for the mean of each guard under every target extension.
    # h <= (.30 x^3)^(-1/2), so all 13 target ratios are < 55.
    eig = Q(".001")
    drift = 1 / (lo * D**3)
    check(
        drift < Q(".000000004") and 55**2 * 13 * drift**2 / eig < Q(".0001") ** 2,
        "guard center",
    )
    return dict(
        anchor=[float(a), float(b)],
        rulers=[float(rdmin), float(rdmax)],
        eta=[float(eta0), float(eta1)],
        scale=[float(k0), float(k1)],
        regression=float(low),
        sd=float(high),
        delta=float(delta),
        upper_far=float(out),
        lower_total=float(full),
        intercept=float(intercept),
        radius=float(room),
        n=n,
        inside=[float(lower), float(upper)],
        available=[float(base_left), float(base_right)],
        short_slack=float(lower - base_left),
        long_slack=float(base_right - upper),
    )


def certify_tail():
    # Mills' upper bounds. exp(-x^2/2) <= inverse of a finite positive Taylor sum.
    def toll(x, n):
        return Q(2, 5) / x / sum((x * x / 2) ** j / factorial(j) for j in range(n + 1))

    check(toll(Q(2), 20) < Q(".05"), "size")
    check(4 * toll(Q("15.9999"), 260) < Q("3e-57"), "power")
    return True


def verify():
    return dict(
        noise=noise_checks(),
        tail=certify_tail(),
        scaled=margins("scaled"),
        integrated=margins("integrated"),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
