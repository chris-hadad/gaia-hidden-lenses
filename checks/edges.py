"""Matter thresholds and an exact 13-coordinate construction, with endpoint sign checks."""

from functools import lru_cache
from analytic import (
    D,
    ONE,
    ZERO,
    M0,
    X,
    K,
    BGS,
    NEED,
    F,
    dec,
    qt,
    constant_h,
    target_integral,
    target_h,
    require,
)
from bounds import Box, ZPAD

FIRST = X[0]
U = D("1e-50")
KK = Box.around(K, U)


def adjusted(x, m):
    return Box.around(qt(x), U) + (M0 - m) * x**3


def level(a, b, m, c):
    c = Box.exact(c)
    return Box(Box.around(F(a, b, m, c.hi)).lo, Box.around(F(a, b, m, c.lo)).hi)


def pt(x, m, c):
    c = Box.exact(c)
    return Box(
        Box.around(constant_h(x, m, c.hi), U).lo,
        Box.around(constant_h(x, m, c.lo), U).hi,
    )


def target(a, b):
    return Box.around(target_integral(a, b))


def vol(dist, height):
    return KK * ((BGS - 1) * dist.square() * height).cbrt()


@lru_cache(maxsize=1)
def target_v():
    return vol(target(ONE, BGS), Box.around(target_h(BGS), U))


def decreasing_root(fn, left, right, rad="2e-14"):
    """Enclose the crossing of a continuous decreasing function by opposite strict signs."""

    # Secants only choose where to look. Certification always evaluates
    # both enclosure endpoints and requires strict, opposite signs.
    a, b, delta = dec(left), dec(right), D(rad)

    def score(x):
        t = fn(x)
        return (t.lo + t.hi) / 2

    fa, fb = score(a), score(b)
    require(fa > 0 > fb, "bad root search interval")
    for i in range(64):
        x = a + (b - a) * fa / (fa - fb) if i % 6 != 5 else (a + b) / 2
        fx = score(x)
        if abs(fx) < D("1e-12") or b - a < 8 * delta:
            lft, rgt = max(dec(left), x - delta), min(dec(right), x + delta)
            if fn(lft).lo > 0 > fn(rgt).hi:
                return Box(lft, rgt)
        if fx > 0:
            a, fa = x, fx
        else:
            b, fb = x, fx
    raise ValueError("uncertified root")


@lru_cache(maxsize=100)
def volume_level(m):
    return decreasing_root(
        lambda c: vol(level(ONE, BGS, m, c), pt(BGS, m, c)) - target_v(), ".65", ".90"
    )


def prefix(m, extra):
    v = adjusted(FIRST, m)
    if not extra:
        return level(ONE, FIRST, m, v) - target(ONE, FIRST)
    return (
        level(ONE, BGS, m, volume_level(m))
        + level(BGS, FIRST, m, v)
        - target(ONE, FIRST)
    )


def up_slack(m):
    # First cell has no left point. Its upper bound comes from q >= 0.
    out = []
    for i, x in enumerate(X):
        left = ONE if i == 0 else X[i - 1]
        d = target(left, x)
        c = adjusted(left, m) if i else ZERO
        out.extend((level(left, x, m, c) - d, d - level(left, x, m, adjusted(x, m))))
    return out


def threshold_up():
    def slack(m):
        terms = up_slack(m)
        return Box(min(t.lo for t in terms), min(t.hi for t in terms))

    root = decreasing_root(slack, ".26", ".28", "2e-12")
    a, b = up_slack(root.lo), up_slack(root.hi)
    return dict(
        m=root.show(13),
        all_at_low=[t.show(16) for t in a],
        violated_at_high={str(i): v.show(16) for i, v in enumerate(b) if v.hi < 0},
    )


def construct(m):
    u = volume_level(m)
    v = adjusted(FIRST, m)
    L = level(ONE, BGS, m, u)
    residual = target(ONE, FIRST) - L
    w = decreasing_root(
        lambda c: level(BGS, FIRST, m, c) - residual, ".65", ".90", "2e-13"
    )
    # Choose a whole interval of plateau proposals for the second cell.
    margin = D(".00002")
    left, right = w.lo - margin, w.hi + margin
    lp = level(BGS, FIRST, m, left) - residual
    rp = level(BGS, FIRST, m, right) - residual
    require(
        u.lo > right > left > v.hi and lp.lo > D("1e-6") and rp.hi < -D("1e-6"),
        "strict plateau",
    )
    require(adjusted(X[-1], m).lo > D(".005"), "positive tail")
    return dict(
        m=str(m),
        V=target_v().show(13),
        first_M=(KK * target(ONE, FIRST)).show(13),
        before_t=u.show(14),
        after_t=w.show(14),
        at_X=v.show(14),
        at_last=adjusted(X[-1], m).show(14),
        L=L.show(14),
        R=residual.show(14),
        H0=(70 / pt(ONE, m, u)).show(11),
        left=str(left),
        right=str(right),
        unscaled_signs=[lp.show(15), rp.show(15)],
    )


def results():
    end = Box.exact(M0) + Box.around(qt(X[-1]), U) / X[-1] ** 3
    cuts = {}
    for add in (False, True):
        m = decreasing_root(lambda c: -prefix(c, add), ".30", ".31", "2e-12")
        cuts["13" if add else "12"] = dict(
            minimum=m.show(13),
            signs=[prefix(a, add).show(16) for a in (m.lo, m.hi)],
            at_030=prefix(M0, add).show(13),
            at_0308=prefix(D(".308"), add).show(13),
            at_0309=prefix(D(".309"), add).show(13),
            max_m_sd=((m - M0) / Box.around(NEED, ZPAD)).show(12),
        )
        if add:
            lo = volume_level(m.hi).lo
            hi = adjusted(FIRST, m.lo).hi
            require(lo - hi > D(".005"), "jump at lower edge")
            cuts["13"]["jump_lower"] = str(lo - hi)
    # Late tail positivity on the observed nodes is mandatory, even if the extrapolation changes.
    require(D(".309") < end.lo < end.hi < D(".31"), "last constraint")
    up = threshold_up()
    # Monotonicity for full-history copies on the increasing side.
    # Critical point of q_T(2.7x-3.6)/(3x^4) on x>4/3.
    roots = critical_points()
    pivot = roots[-1]
    slope = qt(pivot) * (D("2.7") * pivot - D("3.6")) / (3 * pivot**4)
    # Radial-only rising comparison, no interval constraints.
    radial = min(
        (
            Box.exact(M0)
            + (Box.around(qt(y), U) - Box.around(qt(x), U)) / (y**3 - x**3)
        ).lo
        for x, y in zip(X, X[1:])
    )
    return dict(
        decreasing=cuts,
        last_m=end.show(13),
        smooth_13=construct(D(".309")),
        rising=up,
        radial_only_max_m=Box.around(radial, D("1e-40")).show(12),
        full_history_pivot=str(pivot),
        full_history_max_m=str(M0 - slope),
    )


def critical_points():
    # (-6.7 x + 3.6)(2.7 x - 3.6) + 2.7 x^2 = 0
    a, b, c = D("15.39"), D("-33.84"), D("12.96")
    return [(-b + s * (b * b - 4 * a * c).sqrt()) / (2 * a) for s in (-1, 1)]
