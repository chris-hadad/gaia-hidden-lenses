"""Uniform scores for late-time monotone families with independent calibration."""

from functools import lru_cache
from analytic import (
    Z95,
    D,
    X,
    M0,
    R,
    BGS,
    ONE,
    ZERO,
    dec,
    require,
    NEED,
    target_integral,
    target_h,
)
from bounds import Box, mv, power, ip, quad, solve, ZPAD, prob
from edges import KK, vol, level, pt, volume_level, decreasing_root
from geometry import support_up
from measure import covariance, target
from variants import B0, scale, reconstruct

UPPER = D(".31")


def center(x, places=13):
    return ((x.lo + x.hi) / 2).quantize(ONE.scaleb(-places))


def peak(y, offset, sd):
    """Lower margin of a score with the signed support allowance actually used."""
    out = offset.show(16)[1]
    return (y - D(out)) / sd, out


def rising_support(t, m, knots, w):
    """Either volume sign. Negative weights require a free constant prefix at optimum."""
    index = int(t.bgs)
    wt = mv(zip(*t.rows, strict=True), w[index : index + 12])
    if not t.has_m and len(w) > index + 12:
        wt = [a + b * w[-1] for a, b in zip(wt, t.obs, strict=True)]
    if not t.bgs or not w[0]:
        return support_up(t.cells, m, knots, wt)
    k = t.iv
    if w[0] > 0:
        g = [a.g(m, c) for a, c in zip(t.cells, knots, strict=True)]
        L = ip(t.low, g)
        H = g[k]
        V = ((BGS - 1) * L.square() * H).cbrt()
        wt[k] += w[0] * V / (3 * H)
        for j, a in enumerate(t.low):
            wt[j] += a * w[0] * 2 * V / (3 * L)
        return support_up(t.cells, m, knots, wt)
    require(
        k == 1 and wt[0].hi <= 0,
        "negative volume needs nonpositive free prefix coefficient",
    )
    c = knots[k]
    first, h = t.cells[:2]
    L, H = first.g(m, c), h.g(m, c)
    V = ((BGS - 1) * L.square() * H).cbrt()
    dl = first.g(m, c, 3) / h.g(m, c, 3)
    dv = V * (2 * dl / L + 1 / H) / 3
    # At fixed H the smallest L uses the same density as H.
    # L(H) and V(H) for this constant prefix are convex.
    slope = wt[0] * dl + w[0] * dv
    offset = wt[0] * L + w[0] * V - slope * H
    wt[1] += slope
    return offset + support_up(t.cells[1:], m, knots[1:], wt[1:])


def rising_fixed(row, w=None):
    t = reconstruct(row)
    require(
        row["up"] and not t.has_m and t.kind == "ideal" and t.extra != "exact-P",
        "scope",
    )
    m = D(row["lo"])
    require(m == D(row["m"]), "floor")
    knots = list(map(D, row["q"]))
    if w is None:
        f = [a.g(m, c) for a, c in zip(t.cells, knots, strict=True)]
        v = t.vector(f, m, B0)
        diff = [a - b for a, b in zip(t.y, v, strict=True)]
        w = [center(u) for u in solve(t.S, diff)]
        if t.bgs and abs(w[0]) < D("1e-6"):
            w[0] = ZERO
    else:
        w = list(map(dec, w))
    support = rising_support(t, m, knots, w)
    sigma = quad(t.S, w).sqrt()
    d, limit = peak(ip(w, t.y), support, sigma)
    require(d.lo <= D(row["upper"][1]), "support")
    return dict(
        w=list(map(str, w)),
        support=limit,
        sigma=sigma.show(12),
        margin=d.show(10),
        power=power(d).positive().show(10)[0],
    )


def rising_calibrated(row, low, high=UPPER):
    """Bound a full matter interval by a positive homogeneous transformation."""
    t = reconstruct(row)
    require(
        row["up"]
        and t.has_m
        and not t.dual
        and t.kind == "ideal"
        and row["boost"] == "1",
        "anchor",
    )
    g = [cell.g(D(row["m"]), D(c)) for cell, c in zip(t.cells, row["q"], strict=True)]
    rival = t.vector(g, D(row["m"]), D(row["b"]))
    diff = [a - b for a, b in zip(t.y, rival, strict=True)]
    w = [center(v) for v in solve(t.S, diff)]
    if t.extra == "same-fixed":
        w[-1] = ZERO
    baseq = [D(c) * UPPER / D(row["m"]) for c in row["q"]]
    support = rising_support(t, UPPER, baseq, w)
    require(
        support.lo > 0 and D(row["lo"]) <= low < high <= D(row["hi"]) == UPPER,
        "scale direction",
    )
    im = 12 + int(t.bgs)
    wm = ZERO
    wb = w[im + 1] if t.is_joint else ZERO

    def factor(m, b=B0):
        f = (UPPER / Box.exact(m)).sqrt()
        return f * scale(m, b) if t.extra == "joint" else f

    def top(m):
        f = support * factor(m)
        if t.extra != "joint":
            return f + wm * m
        # For b in [.020,.025], tangent to b^.13. Its contact can be arbitrary.
        b0, b1 = D(".020"), D(".025")
        root = (
            dec(
                float(B0)
                * (0.13 * float((f.lo + f.hi) / 2) / (-float(wb * B0))) ** (1 / 0.87)
            )
            if wb < 0
            else b1
        )
        b = min(max(root, b0), b1)
        height = support * factor(m, b)
        slope = D(".13") * height / b + wb
        return height + wm * m + wb * b + slope * Box(b0 - b, b1 - b)

    # Choose the physical-density coefficient to balance the two proven endpoints.
    wm = center((top(low) - top(high)) / (high - low))
    w[im] = wm
    s = max(top(low).hi, top(high).hi)
    sigma = quad(t.S, w).sqrt()
    d, limit = peak(ip(w, t.y), Box.exact(s), sigma)
    p = power(d)
    return dict(
        metric=t.extra,
        sd=row["sd"],
        low=str(low),
        high=str(high),
        bgs=t.bgs,
        knots=list(map(str, baseq)),
        w=list(map(str, w)),
        support=limit,
        sigma=sigma.show(11),
        margin=d.show(9),
        side=None,
        power=p.positive().show(10)[0],
    )


def calibrated_cover(row):
    """Full-band test. Each score changes only its matter coefficient."""
    require(D(row["lo"]) == D(".28") and D(row["hi"]) == UPPER, "domain")
    grid = [D(".28") + j * D(".002") for j in range(16)]
    pieces = [rising_calibrated(row, lo, hi) for lo, hi in zip(grid, grid[1:])]
    n = 12 + int(row["bgs"])
    k = next(i for i, x in enumerate(grid[1:]) if D(row["m"]) <= x)
    ref = pieces[k]
    require(
        all(
            s["w"][:n] + s["w"][n + 1 :] == ref["w"][:n] + ref["w"][n + 1 :]
            for s in pieces
        ),
        "common score",
    )
    S = reconstruct(row).S
    sig = Box.exact(S[n][n]).sqrt()
    v = quad([a[:n] for a in S[:n]], list(map(D, ref["w"][:n]))).sqrt()
    # Given the measured m the worst increment in the threshold envelope
    # is convex. The conditional density is at most .399/v from independent BAO noise.
    lines = []
    for i, s in enumerate(pieces):
        if i == k:
            continue
        dz = Box(*map(D, s["sigma"])) - Box(*map(D, ref["sigma"]))
        gap = D(s["support"]) - D(ref["support"]) + Box.around(Z95, ZPAD) * dz
        lines.append((gap, D(s["w"][n]) - D(ref["w"][n])))

    def envelope(x):
        return max([ZERO] + [(gap - dw * (M0 + x * sig)).hi for gap, dw in lines])

    loss = 2 * prob(-8)
    a = prob(-8)
    left = envelope(-8)
    for i in range(1, 161):
        x = -8 + D(i) / 10
        b = prob(x)
        right = envelope(x)
        loss += (b - a) * max(left, right) * D(".399") / v
        left, a = right, b
    out = ref.copy()
    out["pieces"] = [
        {key: s[key] for key in ("low", "high", "support", "sigma")} | {"wm": s["w"][n]}
        for s in pieces
    ]
    out["envelope_loss"] = loss.show(10)[1]
    out["power"] = (D(ref["power"]) - loss).positive().show(10)[0]
    return out


def extra_cap(which):
    """Necessary precision from a specific exact smooth 13-row match."""
    z = ZERO if which == "P" else D("0." + which[1:])
    x = 1 + z
    m = D(".309")
    u = volume_level(m)
    if which.startswith("T"):
        obs = level(ONE, x, m, u)
        truth = Box.around(target_integral(ONE, x))
    else:
        obs = pt(x, m, u)
        truth = Box.around(target_h(x))
    d = obs / truth - 1
    return dict(
        extra=which,
        fraction=d.show(12),
        necessary_sd=(d.square().sqrt() / Box.around(NEED, ZPAD)).show(12),
    )


@lru_cache(maxsize=700)
def low_bounds(m, p, z):
    """All ratios at and above .295 for constant residual matching the early anchor."""
    if z:
        u = decreasing_root(lambda c: level(ONE, 1 + z, m, c) / z - p, ".25", "1.5")
    else:
        u = 1 / Box.exact(p).square() - m - R
    require(u.lo > 0 and z < BGS - 1, "positive anchor")
    out = [vol(level(ONE, BGS, m, u), pt(BGS, m, u))]
    for x in X[:3]:
        out.extend([KK * level(ONE, x, m, u), KK * pt(x, m, u)])
    return out


def down_score(
    which="P",
    sd=".005",
    mcap=".31",
    bgs=True,
    boost="1",
    radius="5",
    w=None,
):
    # Anchor variable in physical rather than BAO units. It is independent of BAO noise.
    require(which == "P" or which in ("T05", "T10", "T20"), "early anchor")
    z = ZERO if which == "P" else D("0." + which[1:])
    p0 = Box.around(target_integral(ONE, 1 + z)) / z if z else Box.exact(ONE)
    noise = p0 * D(sd)
    cap = D(mcap)
    if D(sd) == 0:
        require(which == "P", "exact anchor must be held exactly")
    pl, ph = (p0 - D(radius) * noise).lo, (p0 + D(radius) * noise).hi
    if D(sd) == 0:
        pl = ph = ONE
    lower, upper, guards = low_bounds(cap, pl, z), low_bounds(cap, ph, z), []
    if D(sd) > 0:
        guards.extend([Box.exact(radius), Box.exact(radius)])
    # Downward-round endpoint bounds before forming the chord. Lowering either endpoint is safe.
    first = 0 if bgs else 1
    y = [Box.around(v, D("1e-18")) for v in target(True)[first:7]]
    S = [
        [Box.exact(t) / D(boost) ** 2 for t in row[: len(y)]]
        for row in covariance("release", bgs)[: len(y)]
    ]
    slope = [
        (Box.exact(b.lo) - a.lo) / (ph - pl) if ph != pl else Box.exact(0)
        for a, b in zip(lower[first:], upper[first:], strict=True)
    ]
    require(w is not None, "missing proposed score")
    w = list(map(dec, w))
    require(min(w) >= 0 and max(w) > 0, "score signs")
    # Compute an exact signed weight on p and certify a bound at both endpoints.
    alpha = center(ip(slope, w), 12)
    sup = max(
        (alpha * p - ip(w, bounds[first:])).hi
        for p, bounds in ((pl, lower), (ph, upper))
    )
    sigma = (quad(S, w) + (alpha * noise).square()).sqrt()
    d, bound = peak(alpha * p0 - ip(w, y), Box.exact(sup), sigma)
    power_floor = power(d) - sum(1 - power(v) for v in guards)
    return dict(
        extra=which,
        sd=sd,
        mcap=mcap,
        bgs=bgs,
        boost=boost,
        radius=radius,
        w=list(map(str, w)),
        alpha=str(alpha),
        support=bound,
        sigma=sigma.show(11),
        margin=d.show(10),
        side=[x.show(9) for x in guards],
        power=power_floor.positive().show(10)[0],
    )
