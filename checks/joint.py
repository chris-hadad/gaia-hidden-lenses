"""A complementary forecast. Two calibration channels, one fixed decision, all nuisances."""

from functools import lru_cache
from itertools import product

from analytic import D, ONE, ZERO, M0, dec, require, Z95, target_integral
from bounds import Box, power, ip, quad, mv, prob, ZPAD
from duality import exponential
from variants import cmb, diagadd, B0, scale
from calibrate import peak, low_bounds
from measure import target, covariance


def calibration(name):
    if name == "joint":
        return cmb()
    return [[D(name) ** 2, ZERO], [ZERO, D(".0001") ** 2]]


@lru_cache(maxsize=6)
def data(name, sd, radius, z):
    # The final dummy coordinate for a one-dimensional calibration is assigned weight zero.
    require(z in (ZERO, D(".05"), D(".10"), D(".20")), "early integral")
    p = Box.around(target_integral(ONE, 1 + z)) / z if z else Box.exact(1)
    Dp = D(sd) * p
    p0, p1 = (p - D(radius) * Dp).lo, (p + D(radius) * Dp).hi
    b0, b1 = (D(".0219"), D(".02298")) if name == "joint" else (B0, B0)
    S = diagadd(
        diagadd([r[:7] for r in covariance("release", True)[:7]], [[Dp.square()]]),
        calibration(name),
    )
    y = [Box.around(t, D("1e-18")) for t in target(True)[:7]] + [p, M0, B0]
    points = []
    # The response is concave separately in p and b. At fixed p,b the
    # upper second-derivative bound in POWER.md controls the m chords.
    require(D(".85") < p0 < p1 < D("1.1"), "early range")
    step = D(".001")
    error = D(650) * step * step / 8
    for i in range(31):
        m = D(".28") + i * step
        for p, b in product((p0, p1), sorted({b0, b1})):
            obs = low_bounds(m, p, z)
            f = scale(m, b) if name == "joint" else ONE
            lower = [f * v - error for v in obs]
            points.append(lower + [p, m, b])
    return points, y, S


def joint_down(name, sd, radius="5.4", z="0", w=None):
    points, y, S = data(name, sd, radius, D(z))
    require(w is not None, "missing proposed score")
    w = list(map(dec, w))
    require(
        len(w) == 10 and max(w[:7]) <= 0 and (name == "joint" or w[-1] == 0),
        "weight sign",
    )
    sup = max(ip(w, row).hi for row in points)
    sigma = quad(S, w).sqrt()
    margin, limit = peak(ip(w, y), Box.exact(sup), sigma)
    guards = [Box.exact(radius)] * 2
    if name == "joint":
        guards += [D(".00054") / Box.exact(cmb()[1][1]).sqrt()] * 2
    floor = power(margin) - sum(1 - power(d) for d in guards)
    return dict(
        name=name,
        z=z,
        sd=sd,
        radius=radius,
        weights=list(map(str, w)),
        side=[a.show(8) for a in guards],
        support=limit,
        sd_score=sigma.show(11),
        margin=margin.show(9),
        power=floor.positive().show(10)[0],
    )


def bivariate(x, y, r, n=96):
    # Rectangle enclosure of the integrated bivariate normal density at the thresholds.
    require(-1 < r.lo <= r.hi < 1, "nonsingular comparison")
    pi = Box.around(
        D("3.1415926535897932384626433832795028841971693993751"), D("1e-47")
    )
    base = prob(x) * prob(y)
    for i in range(n):
        t = Box(D(i), D(i + 1)) * r / n
        v = 1 - t.square()
        f = exponential(-(x.square() - 2 * t * x * y + y.square()) / (2 * v)) / (
            2 * pi * v.sqrt()
        )
        base += f * r / n
    return base


def combine(up, down, eps="0", matter_error="0", anchor_error="0"):
    # Order [13 ratios, physical anchor p, m, b]. Missing b has zero coefficient.
    name = down["name"]
    require(
        up["bgs"]
        and (
            up["metric"] == "joint"
            if name == "joint"
            else up["metric"] == "matter" and up["sd"] == name
        ),
        "same experiment",
    )
    a = list(map(D, up["w"]))
    a.insert(13, ZERO)
    if name != "joint":
        a.append(ZERO)
    b = list(map(D, down["weights"]))
    b[7:7] = [ZERO] * 6
    _, y_small, S_small = data(name, down["sd"], down["radius"], D(down["z"]))
    S = diagadd(covariance("release", True), [row[7:] for row in S_small[7:]])
    s1, s2 = quad(S, a).sqrt(), quad(S, b).sqrt()
    rho = ip(a, mv(S, b)) / (s1 * s2)
    yt = [Box.around(t, D("1e-18")) for t in target(True)]

    def erode(w, sigma):
        # Identical caps for each true mean. Signs may be different in rival and target.
        bias = ip(list(map(abs, w[:13])), yt) * D(eps)
        bias += abs(w[14]) * D(matter_error) + abs(w[13]) * D(anchor_error) * y_small[7]
        return 2 * bias / sigma

    z = Box.around(Z95, ZPAD)
    t1 = D(up["margin"][0]) - z - erode(a, s1)
    t2 = D(down["margin"][0]) - z - erode(b, s2)
    primary = bivariate(t1, t2, rho)
    missed = Box.exact(0)
    require(
        "pieces" in up
        and D(up["pieces"][0]["low"]) == D(".28")
        and D(up["pieces"][-1]["high"]) == D(".31"),
        "incomplete cover",
    )
    # A common added allowance for all up scores preserves their envelope gap.
    # A physical bias in m can also shift the observed coordinate in that envelope.
    missed += D(up["envelope_loss"])
    if D(matter_error):
        max_delta = max(abs(D(piece["wm"]) - a[14]) for piece in up["pieces"])
        v = quad(covariance("release", True), a[:13]).sqrt()
        missed += 2 * D(".399") * D(matter_error) * max_delta / v
    for i, side in enumerate(down["side"]):
        margin = Box.exact(side[0])
        if i < 2:
            margin -= 2 * D(anchor_error) / Box.exact(down["sd"])
        missed += 1 - power(margin)
    return dict(
        correlation=rho.show(9),
        pair=primary.show(9),
        guards_miss=missed.show(9)[1],
        target_bao_fraction=eps,
        m_bias=matter_error,
        relative_p_bias=anchor_error,
        lower=(primary - missed).positive().show(9)[0],
    )
