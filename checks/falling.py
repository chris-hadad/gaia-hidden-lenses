"""Gaussian certificates for every nonincreasing density, including unbounded initial levels."""

from functools import lru_cache

from analytic import (
    D,
    F,
    ONE,
    ZERO,
    BGS,
    M0,
    X,
    constant_h,
    require,
    target_integral,
)
from bounds import Box, ip, quad, power
from candles import E, B0, KK, MAG, target_bao, multiplier, ln, exp, matrix

LOW = D(".28")
TOP = D(".31")


def read_weights(row, n):
    vals = list(map(D, row))
    require(
        n == len(vals)
        and sum(vals) == ZERO
        and all(v.as_tuple().exponent >= -15 and abs(v) < 100000 for v in vals),
        "exact offset",
    )
    return vals


@lru_cache(maxsize=1280)
def template(z, u):
    require(0 < u <= 5 and z[-1] < X[1] - ONE, "falling knot range")
    grid = sorted({ONE + t for t in z} | {D("1.05"), BGS, X[0], X[1], X[2]})
    accum = E(0)
    sums = {}
    for left, x in zip([ONE] + grid[:-1], grid, strict=True):
        accum += Box.around(F(left, x, LOW, u))
        sums[x] = accum

    def h(x):
        return Box.around(constant_h(x, LOW, u))

    G = [
        KK * t
        for t in (
            ((BGS - 1) * sums[BGS].square() * h(BGS)).cbrt(),
            sums[X[0]],
            h(X[0]),
            sums[X[1]],
            h(X[1]),
            sums[X[2]],
        )
    ]
    S = [MAG * ln(sums[ONE + t] / Box.around(target_integral(ONE, ONE + t))) for t in z]
    return G, S, sums[D("1.05")] / Box.around(target_integral(ONE, D("1.05")))


def lower_at(L, cal, wm, wb):
    """Joint lower bound in m,b at fixed normalized level."""
    if cal == "fixed":
        return L * (E(LOW) / M0).sqrt()
    if L.lo <= 0:
        require(cal == "matter" and wm <= 0, "negative term")
        # If L straddles zero, minimize using its lower end. The objective is then concave.
        return min((L.lo * (E(LOW) / m).sqrt() - wm * (m - M0)).lo for m in (LOW, TOP))
    require(wm <= 0 and L.lo > 0, "orientation")
    bset = [B0] if cal != "shared" else [D(".02184"), D(".02304")]
    p = D(".27") if cal == "shared" else D(".5")

    def for_b(b):
        A = L * multiplier(cal, M0, b) * (E(LOW) / M0).sqrt()
        # A (m/.3)^(-p) - wm*(m-.3) - wb*(b-b0)
        m = (
            TOP
            if wm == 0
            else min(TOP, max(LOW, M0 * exp(ln(p * A / (-wm * M0)) / (ONE + p)).lo))
        )
        val = A * exp(-p * ln(E(m) / M0))
        exact = val - wm * (E(m) - M0) - wb * (E(b) - B0)
        grad = -p * val / m - wm
        return min((exact + grad * (E(v) - m)).lo for v in (LOW, TOP))

    return min(map(for_b, bset))


def volume_payment(w):
    """For positive volume weight, later negative terms absorb both early excesses."""
    require(len(w) == 6 and w[0] > 0 and max(w[1:]) <= 0, "volume signs")
    require(2 * w[0] / 3 < -sum(w[1::2]), "volume area")
    total = E(0)
    for i, x in enumerate(X[:3]):
        ratio = E(BGS) / x
        # Lower bounds for the cubic height ratio and its integral, from the volume point.
        kernel = ratio * ratio * ratio * ratio.sqrt()
        total -= w[2 * i + 1] * D(".99") * BGS * (1 - kernel) / D("3.5")
        if i < 2:
            total -= w[2 * i + 2] * D(".99") * kernel * ratio
    require(total.lo > w[0] * D(".295") * D("1.35") / 3, "volume height")


def certificate(law, trial):
    require(
        law.h == 13
        and law.bias in ("none", "step")
        and law.case["response"] == "knot"
        and law.offset
        and law.z[0] == D(".05"),
        "falling scope",
    )
    w = list(map(D, trial["wB"]))
    wm, wb = map(D, trial["coeff"])
    alpha = D(trial["anchor"])
    require(
        alpha == 0 or (alpha > 0 and law.anchor > 0 and law.cal in ("matter", "fixed")),
        "anchor",
    )
    v = read_weights(trial["wC"], len(law.z))
    stress = (
        2 * law.eps * abs(sum(a for a, t in zip(v, law.z) if t <= D(".1")))
        if law.bias == "step"
        else ZERO
    )
    require(
        len(w) == 6
        and max(w[1:]) <= 0
        and min(w) < 0
        and all(v[i] >= 0 if t <= D(".2") else v[i] <= 0 for i, t in enumerate(law.z))
        and any(v)
        and D(".2") in law.z,
        "pivot signs",
    )
    if w[0] > 0:
        require(not alpha and law.rho < 0, "signed volume scope")
        volume_payment(w)
    require(
        wm <= 0
        and (wm == 0 or law.cal in ("matter", "pair", "shared"))
        and (wb == 0 or law.cal == "shared"),
        "calibration weights",
    )
    active = tuple(t for i, t in enumerate(law.z) if v[i] != 0)
    selected = [d for d in v if d]
    B = (
        quad([r[:6] for r in law.B[:6]], w) / law.f**2
        + (E(alpha) * law.anchor).square()
    )
    cal = matrix(law.cal, law.matter_sd)
    C = quad(cal, [wm, wb][: len(cal)]) / law.boost**2 if cal else E(0)
    sdP = (B + C).sqrt()
    sdS = quad(law.C, v).sqrt() / law.f
    require(sdS.lo > 0 and sdP.lo > 0, "positive SD")
    center = ip(w, target_bao()[:6]) + alpha

    # P is the negative BAO and calibration score, relative to the target.
    def sample(u):
        G, S, T = template(active, u)
        L = -ip(w, G)
        return (
            (E(lower_at(L - alpha * T, law.cal, wm, wb)) + center).lo,
            (ip(selected, S) + stress).hi,
            (L + max(ZERO, w[0]) * G[0]).hi,
        )

    start, end, step = map(D, trial["grid"])
    require(
        D(".35") <= start < end <= D("2")
        and D(".001") <= step <= D(".05")
        and (end - start) % step == 0,
        "support mesh",
    )
    nodes = [start + i * step for i in range(int((end - start) / step) + 1)]
    if alpha:
        # Vary only the BAO coefficients across cells. The measured absolute
        # distance is much noisier than this particular acoustic combination.
        vals = []
        abs_mean = ip(w, target_bao()[:6])
        for u in nodes:
            G, S, T = template(active, u)
            vals.append((-ip(w, G), ip(selected, S) + stress, T))
        slopes = []
        for x, r0, r1 in zip(nodes[:-1], vals[:-1], vals[1:], strict=True):
            L, S, T = r0
            L1, S1, T1 = r1
            guess = ((S - S1) * (E(M0) / LOW).sqrt() + alpha * (T - T1)) / (L - L1)
            mult = guess.lo.quantize(D("1e-12"))
            require(0 < mult < 4, "BAO multiplier")

            def bound(row):
                g, s, h = row
                low = lower_at(mult * g - alpha * h, law.cal, wm, wb)
                return (s - mult * abs_mean - alpha - low).hi

            pad = E(".75") * mult * L / (E(LOW) + x).square() * step**2 / 8
            slopes.append((mult, (max(bound(r0), bound(r1)) + pad).hi))
        first = template(active, start)[0][0]
        zlow = (
            ((E(LOW) / TOP).sqrt() * first - target_bao()[0])
            * law.f
            / E(law.B[0][0]).sqrt()
        )
        zhigh = (1 - template(active, end)[2]) / law.anchor
        require(zlow.lo > 5 and zhigh.lo > 5, "absolute guards")
        return slopes, 2 - power(zlow) - power(zhigh), B, C
    table = list(map(sample, nodes))
    # For a true P at or above the first lower bound, require the observation below it - z95*sdP.
    lower_guard = E(table[0][0]) / sdP
    require(lower_guard.lo > 5, "P guard margin")
    guard = 1 - power(lower_guard)
    if law.cal == "shared":
        # Either endpoint of the declared b guard is six standard deviations away.
        guard += 2 * (1 - power(E(".00060") * law.boost / law.U[1][1].sqrt()))
    # Large u: the monotone log contrast alone covers every value including the limit.

    slopes = [(ZERO, table[-1][1])]
    for j, ((a0, b0, top), (a1, b1, _)) in enumerate(zip(table, table[1:])):
        require(a0 > a1 and b0 > b1, "chord order")
        # c(m,b) <= 1.1 and G'' <= .75 G/(.28+u)^2 componentwise.
        loss = (
            E("1.1") * D(".75") * top / (E(LOW) + nodes[j]).square() * step**2 / 8
        ).hi
        slope = E(b0 - b1) / (a0 - a1)
        # Any positive slope is valid when both upper intercepts are taken.
        mult = min(D(2), D(str(slope.lo)).quantize(D("1e-14")))
        require(mult > 0, "positive slope")
        rhs = max((E(y) - mult * (E(x) - loss)).hi for x, y in ((a0, b0), (a1, b1)))
        slopes.append((mult, rhs))
    return slopes, guard, sdP, sdS
