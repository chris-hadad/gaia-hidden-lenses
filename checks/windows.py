"""A local supporting inequality for decreasing histories with BGS and a shared-node response."""

from functools import lru_cache
from itertools import product

from analytic import ONE, D, X, R, BGS, F, base, constant_h, integrate, require
from bounds import Box, power, price, ip, quad
from edges import KK, level, pt, vol, decreasing_root
from variants import reconstruct

LAST = X[-1]
WEIGHT = tuple(Box.exact(j) / 208 for j in (49, 104, 55))
MC = D(".3091424512749")
IDX = (0, 1, 2, 12)


def mean(v):
    return ((v.lo + v.hi) / 2).quantize(D("1e-14"))


def nodes(kind):
    require(kind in ("overlap", "shifted"), "window")
    return (D("1.400") if kind == "overlap" else D("1.390"), X[0], D("1.608"))


def ordering(xs):
    # Range for prefix density after shifting m to any admissible upper bound near MC.
    previous = D("1000")
    result = []
    for j, x in enumerate(xs):
        a = BGS if j == 0 else xs[j - 1]
        low = (x - a) * sum(WEIGHT[j:]) / WEIGHT[j]
        ratio = Box.exact(base(x, D(".31")) - D(".13")) / (
            base(a, D(".307")) - D(".13")
        )
        upper = low * ratio * ratio.sqrt()
        require(previous > upper.hi, "cell derivative ordering")
        result.append(Box(low.lo, upper.hi).show(8))
        previous = low.lo
    return result


@lru_cache(maxsize=100)
def from_v(m, V):
    return decreasing_root(
        lambda c: vol(level(ONE, BGS, m, c), pt(BGS, m, c)) - V, ".6", ".9"
    )


@lru_cache(maxsize=120)
def from_h(xs, m, H):
    return decreasing_root(
        lambda c: KK * ip(WEIGHT, [pt(x, m, c) for x in xs]) - H, ".6", ".9"
    )


def cap(xs, m, V, H):
    u, c = from_v(m, V), from_h(xs, m, H)
    return KK * (level(ONE, BGS, m, u) + ip(WEIGHT, [level(BGS, x, m, c) for x in xs]))


def matter(Z):
    return ((KK / Z).square() - R * LAST**4) / LAST**3


def cube(h):
    return h.square() * h


def moments(a, b, m, c):
    """Uniform bounds for integrals of h^3 and x^3 h^3 at a varying constant."""

    def eval_at(k, u):
        return (
            F(a, b, k, u, 3),
            integrate(lambda x: x**3 * constant_h(x, k, u) ** 3, a, b),
        )

    low = eval_at(m.hi, c.hi)
    high = eval_at(m.lo, c.lo)
    return [
        Box(Box.around(lo).lo, Box.around(hi).hi)
        for lo, hi in zip(low, high, strict=True)
    ]


def slopes(xs, V, H, Z):
    """Derivatives of the cap at fixed measured V and H. m is bounded by the last radial Z."""
    m = matter(Z)
    require(D(".307") < m.lo <= m.hi < D(".31"), "calibration window")
    u = Box(from_v(m.hi, V).lo, from_v(m.lo, V).hi)
    c = Box(from_h(xs, m.hi, H).lo, from_h(xs, m.lo, H).hi)
    L = Box(level(ONE, BGS, m.hi, u.hi).lo, level(ONE, BGS, m.lo, u.lo).hi)
    ht = Box(pt(BGS, m.hi, u.hi).lo, pt(BGS, m.lo, u.lo).hi)
    g, j = moments(ONE, BGS, m, u)
    denom = 2 * g / L + ht.square()
    dl = ht.square() * (BGS**3 * g - j) / (2 * denom)
    dv = 3 * KK * g / (V * denom)
    hs = [Box(pt(x, m.hi, c.hi).lo, pt(x, m.lo, c.lo).hi) for x in xs]
    point = ip(WEIGHT, [cube(h) for h in hs])
    center = ip(WEIGHT, [x**3 * cube(h) for x, h in zip(xs, hs, strict=True)]) / point
    totals = [moments(BGS, x, m, c) for x in xs]
    J = ip(WEIGHT, [a for a, _ in totals])
    Jx = ip(WEIGHT, [a for _, a in totals])
    dr = (center * J - Jx) / 2
    dh = J / point
    dz = KK * (dl + dr) * (-2) * KK.square() / (LAST**3 * cube(Z))
    return dv, dh, dz


def loss(d, f):
    return 1 - power(Box.exact(d) * f)


def joint_power(lower, side, rising_distance, f):
    # Six side tests define an intersection-union test together with the main score
    # and the independently certified nondecreasing score.
    return (
        1 - loss(lower, f) - 6 * loss(side, f) - loss(rising_distance, f)
    ).positive()


def certify(kind, witness, rise):
    xs = nodes(kind)
    raw = witness
    trials = reconstruct(raw)
    require(
        raw["kind"] == kind
        and raw["bgs"]
        and raw["extra"] == "none"
        and not raw["up"]
        and D(raw["m"]) >= D(".288")
        and raw["metric"] == "release"
        and raw["boost"] == "1",
        "witness",
    )
    upper = D(raw["upper"][1])
    S = [[trials.S[i][j] for j in IDX] for i in IDX]
    V, M, H, Z = [trials.y[i] for i in IDX]
    # All support statements below concern true noiseless means, not a selection on observed values.
    rad = D(".040") if kind == "overlap" else D(".055")
    dv, dh, dz = slopes(xs, V, H, Z)
    A, B, C = map(mean, (dv, dh, -dz))
    w = [-A, ONE, -B, C]
    width = [v[i].sqrt() * rad for i, v in enumerate(S)]
    zbox = Box((Z - width[3]).lo, (Z + width[3]).hi)
    require(upper < rad and C > 0, "exterior")
    sup = []
    # Convex in each of V and H for fixed Z. Control the remaining
    # dependence on Z by an interval mean value bound at each corner.
    for i, j in product((-1, 1), repeat=2):
        v = V + i * width[0]
        h = H + j * width[2]
        # Use a common score on the entire box. Partition solely to tighten the bound.
        grid = (
            [zbox.lo]
            + [zbox.lo + (zbox.hi - zbox.lo) * j / 8 for j in range(1, 8)]
            + [zbox.hi]
        )
        for lo, hi in zip(grid, grid[1:]):
            m0 = mean(matter(Box.exact((lo + hi) / 2)))
            z0 = KK * pt(LAST, m0, D(0))
            require(lo < z0.lo < z0.hi < hi, "last coordinate")
            seg = Box(lo, hi)
            deriv = slopes(xs, v, h, seg)[2] + C
            top = cap(xs, m0, v, h) - A * v - B * h + C * z0 + deriv * (seg - z0)
            sup.append(top.hi)
    bound = max(sup)
    margin = (ip(w, [V, M, H, Z]) - bound) / quad(S, w).sqrt()
    require(0 < margin.lo < upper and margin.lo < rad, "pair")
    interval = Box(margin.lo, upper)
    up = rise
    require(
        {D(r["m"]) for r in up} == {D(".28"), D(".288")}
        and all(r["case"] == kind and r["metric"] == "release" for r in up),
        "window controls",
    )
    up_min = min(D(x["distance"][0]) for x in up)
    require(up_min > rad, "rising price")
    # Round sufficient factors *up*. The score is used at the exact mathematical threshold.
    f = int(price(margin.lo).hi * 10) / 10
    f = D(str(f))
    while joint_power(margin.lo, rad, up_min, f).lo < D(".80"):
        f += D(".1")
    d0 = M - cap(xs, D(".31"), V, H)
    require(d0.lo > 0, "operator alone")
    return dict(
        kind=kind,
        derivative_ranges=ordering(xs),
        worst_m_gap=d0.show(11),
        central_gap=(M - cap(xs, MC, V, H)).show(11),
        local_score=[str(x) for x in w],
        support=str(bound),
        sd=quad(S, w).sqrt().show(12),
        side_sd=str(rad),
        distance=interval.show(10),
        cap=power(upper).show(9)[1],
        necessary_factor=price(upper).show(8)[0],
        sufficient_factor=str(f),
        at_sufficient=joint_power(margin.lo, rad, up_min, f).show(9)[0],
        witness=raw,
    )
