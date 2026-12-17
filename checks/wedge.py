"""A single test for the union. Two rotated half-planes share their boundary cost."""

from decimal import ROUND_CEILING
from functools import lru_cache

from analytic import D, ONE, ZERO, require
from bounds import ip, mv
from candles import E, M0, B0, exp, ln, target_bao, cross
from falling import certificate as falling, LOW, TOP
from layers import certificate as rising, scale
from mixture import cdf_at, phi
from joint_normal import rectangle, support


@lru_cache(maxsize=1)
def weights():
    # For a convex function on [-8,8] the chords are upper bounds.
    pts = [D(i) / 10 for i in range(-80, 81)]
    pdf = [phi(t) for t in pts]
    cdf = [cdf_at(t) for t in pts]
    coeff = [E(0)] * len(pts)
    for i, (x, y) in enumerate(zip(pts, pts[1:])):
        mass = cdf[i + 1] - cdf[i]
        rhs = (pdf[i] - pdf[i + 1] - mass * x) / (y - x)
        coeff[i] += mass - rhs
        coeff[i + 1] += rhs
    return pts, coeff


def one_dim(rows):
    if not rows:
        return E(0)
    grid, coefs = weights()
    # Bound the actual upper envelope on the grid with outward decimal products.
    values = [
        max(
            ZERO,
            max(
                (a + b * x).next_plus() if x >= 0 else (a + d * x).next_plus()
                for a, b, d in rows
            ),
        )
        + D("1e-42")
        for x in grid
    ]
    return ip(coefs, values)


def excess(rows, sd):
    """Bound a target miss from the extra cuts by conditional Gaussian anti-concentration."""
    require(sd.lo > 0, "independent noise")
    if not rows:
        return E(0)
    if len(rows[0]) == 2:
        Y = one_dim([(x.hi, y.hi, y.lo) for x, y in rows])
    else:
        # Jensen separates the two affine directions. Any split gives a valid upper bound.
        candidates = []
        for k in (D(".025"), D(".075"), D(".15")):
            terms = []
            for j, p in [(1, k), (2, ONE - k)]:
                terms.append(one_dim([((p * r[0]).hi, r[j].hi, r[j].lo) for r in rows]))
            candidates.append(sum(terms, E(0)).hi)
        Y = E(min(candidates))
    return D(".399") * Y / sd + D("4e-15")


def rising_cuts(law, u, w, s):
    """Cover a curved ruler by endpoint tests in the relative measurement scale."""
    b = ip(w, target_bao())
    if law.cal in ("none", "fixed"):
        return [(ONE, ZERO, ZERO, E(s) - b)]
    p, q = (D(".27"), D(".13")) if law.cal == "shared" else (D(".5"), ZERO)
    m1, b1 = map(D, u["mb"])
    base = scale(law.cal, m1, b1)
    low = (scale(law.cal, TOP, D(".020")) / base).lo
    high = (scale(law.cal, LOW, D(".025")) / base).hi
    step = D(".001")
    extent = (max(ONE - low, high - ONE, step) / step).to_integral_value(
        rounding=ROUND_CEILING
    ) + 1
    n = int(extent)
    require(ONE - n * step < low < high < ONE + n * step and n <= 130, "scale cover")
    wb = (-q * s / b1).quantize(D("1e-10"))

    def value(theta, slope):
        first = E(slope) * m1 * exp(-ln(theta) / p)
        # At fixed scale, m = m1*theta^(-1/p)*(b/b1)^(q/p).
        if q:
            v = E(q) / p
            best = (ONE - v) * first * exp(v / (ONE - v) * ln(v * first / (-wb * b1)))
        else:
            best = first
        return theta * E(s) - b + best - slope * M0 - wb * B0

    out = []
    for i in range(-n, n):
        x = ONE + step * i
        y = x + step
        mid = (x + y) / 2
        slope = (p * E(s) / m1 * exp((1 + E(1 - q) / p) * ln(mid))).lo.quantize(
            D("1e-11")
        )
        require(slope > 0 and (not q or wb < 0), "calibration signs")
        out.extend((theta, slope, wb, value(theta, slope)) for theta in (x, y))
    return out


def covariance(law, w, v):
    # A, S, m, b for the rising statistic. B, T for the falling one.
    wB = list(map(D, w["wB"]))
    wS = list(map(D, w["wC"]))
    vB = list(map(D, v["wB"])) + [ZERO] * 7
    vC = list(map(D, v["wC"]))
    vm, vb = map(D, v["coeff"])
    nuisance = 5 if D(v["anchor"]) else 4
    C = [[E(0) for _ in range(6)] for _ in range(6)]
    for matrix, idx, vec, scale_factor in [
        (law.B, [0, 4], [wB, vB], law.f),
        (law.C, [1, 5], [wS, vC], law.f),
        (law.U, [2, 3, nuisance], [[1, 0], [0, 1], [vm, vb]], law.boost),
    ]:
        if not matrix:
            continue
        for i, u in zip(idx, vec):
            z = mv(matrix, u[: len(matrix)])
            for j, g in zip(idx, vec):
                C[i][j] += ip(g[: len(matrix)], z) / scale_factor**2
    C[nuisance][nuisance] += (E(v["anchor"]) * law.anchor).square()
    if law.rho:
        for i, vector in [(0, wB), (4, vB)]:
            for j, direction in [(1, wS), (5, vC)]:
                cov = cross(law, vector, direction)
                C[i][j] += cov
                C[j][i] += cov
    return C


def subtract(x, a, y):
    return [E(s) - a * t for s, t in zip(x, y, strict=True)]


def scalar(x, k):
    return [k * t for t in x]


def norm(C, x):
    return ip(x, mv(C, x)).sqrt()


def rho(C, x, y):
    return ip(x, mv(C, y)) / (norm(C, x) * norm(C, y))


def threshold(C, ref, other, coef):
    x, y = norm(C, ref), norm(C, other)
    return x * support(coef * y / x, rho(C, ref, other))


def conditional_sd(C, ref, indices):
    c = mv(C, ref)
    result = ip(ref, c)
    for i in indices:
        if C[i][i].hi > 0:
            require(
                all(j == i or C[i][j].lo <= 0 <= C[i][j].hi for j in indices),
                "dependent axes",
            )
            result -= c[i].square() / C[i][i]
    return result.sqrt()


def test(law, plan, verbose=False):
    u, v = plan["up"], plan["down"]
    a, t = map(D, plan["tilt"])
    k = ONE - a * t
    require(
        0 < a < 1
        and 0 < t < 1
        and k > 0
        and a.as_tuple().exponent >= -9
        and t.as_tuple().exponent >= -9,
        "wedge orientation",
    )
    proof = rising(law, u, budget=80)
    upper = D(proof["support"][1])
    up = rising_cuts(law, u, list(map(D, u["wB"])), upper)
    down, guard, _, _ = falling(law, v)
    C = covariance(law, u, v)
    # Express each of two lists of inequalities in a common six-coordinate Gaussian space.
    first = [([ONE, theta, slope, wb, ZERO, ZERO], sup) for theta, slope, wb, sup in up]
    second = [([ZERO, ZERO, ZERO, ZERO, slope, ONE], E(sup)) for slope, sup in down]

    def normalized(rows):
        index = max(
            range(len(rows)), key=lambda j: (rows[j][1] / norm(C, rows[j][0])).hi
        )
        sd = norm(C, rows[index][0])
        cuts = [(scalar(x, 1 / sd), y / sd) for x, y in rows]
        return cuts[index], cuts

    (U, mu), first = normalized(first)
    (V, nu), second = normalized(second)
    P, Q = subtract(U, a, V), subtract(V, t, U)
    sp, sq = norm(C, P), norm(C, Q)
    corr = rho(C, P, Q)
    h = k * mu + threshold(C, P, Q, a)
    j = k * nu + threshold(C, Q, P, t)
    cp = ((h - a * j) / k).hi
    cq = ((j - t * h) / k).hi
    base = rectangle(-E(cp) / sp, -E(cq) / sq, corr)
    other_end = base
    if law.bias == "step":
        # Center the falling candle score on its least favorable signed shift.
        # Every falling cut moves by exactly the same amount when this bias changes.
        delta = (
            2
            * law.eps
            * abs(sum(D(d) for d, x in zip(v["wC"], law.z) if x <= D(".1")))
            * V[5]
        )
        other_end = rectangle((-E(cp) - a * delta) / sp, (-E(cq) + delta) / sq, corr)
        if other_end.lo < base.lo:
            base = other_end
    # For each side only the one adjusted facet is required. Its partner is fixed.
    losses = []
    extra = []
    for ref, other, cuts, coef, cut, partner, axes in [
        (P, Q, first, a, cp, cq, [1, 2]),
        (Q, P, second, t, cq, cp, [4]),
    ]:
        shifts = []
        for x, limit in cuts:
            adj = subtract(scalar(x, k), coef, other)
            rhs = (k * limit + threshold(C, adj, other, coef) - coef * partner).hi
            diff = subtract(ref, ONE, adj)
            require(
                all(
                    i in axes or (z.lo <= 0 <= z.hi and z.hi - z.lo < D("1e-35"))
                    for i, z in enumerate(diff)
                ),
                "lost coordinate",
            )
            shifts.append([E(rhs) - cut] + [diff[i] * C[i][i].sqrt() for i in axes])
        losses.append(excess(shifts, conditional_sd(C, ref, axes)))
        if verbose:
            extra.append(shifts)
    cost = guard + D(proof["guard"])
    value = base - sum(losses, E(0)) - cost
    result = dict(
        lower=E(value.lo).show(9)[0],
        reference=base.show(9),
        step_endpoint=other_end.show(9),
        charged=[E(y.hi).show(10)[1] for y in (*losses, cost)],
        guard_terms=[proof["guard"], guard.show(11)[1]],
        caps=[mu.show(8), nu.show(8)],
        original_rho=rho(C, U, V).show(9),
        rotated_rho=corr.show(9),
        omega=[str(cp), str(cq)],
        cover=[len(first), len(second)],
        layer=proof,
    )
    if verbose:
        return result, extra, (C, U, V, P, Q, first, second)
    return result
