"""One-dimensional support proof for the rising family, with signed logarithms and volume."""

from functools import lru_cache
import heapq

from analytic import (
    BGS,
    D,
    F,
    M0,
    ONE,
    R,
    X,
    ZERO,
    constant_h,
    require,
    target_integral,
)
from bounds import Box, ip, quad, power
from candles import E, KK, MAG, integrated, ln, observed, target_bao, cross
from falling import LOW, TOP, read_weights
from candles import multiplier

CAP = D(5)


def scale(cal, m, b):
    return (E(TOP) / m).sqrt() * multiplier(cal, m, b)


def basis(law, trial):
    require(
        law.h == 13
        and law.bias in ("none", "step")
        and law.case["response"] == "knot"
        and law.offset
        and len(law.z) == 22,
        "rising scope",
    )
    w = list(map(D, trial["wB"]))
    sn = read_weights(trial["wC"], law.n)
    require(
        law.bias != "step" or sum(v for v, t in zip(sn, law.z) if t <= D(".1")) == 0,
        "step sensitivity on rising side",
    )
    require(
        len(w) == 13 and w[0] <= 0 and law.z[-1] < X[-1] - ONE and len(law.parts) == 36,
        "absent knots",
    )
    m = law.floor if law.cal == "none" else M0 if law.cal == "fixed" else TOP
    m1, b1 = map(D, trial["mb"])
    require(LOW <= m1 <= TOP and D(".020") <= b1 <= D(".025"), "reference")
    norm = E(1) if law.cal in ("none", "fixed") else scale(law.cal, m1, b1)
    # q here is only an ordered comparison level. No matter-density rounding is needed in the test.
    rho = m / m1
    levels = list(map(D, trial["q"]))
    q = [
        (rho * d + (rho - 1) * R * ((left + right) / 2) ** 4).quantize(D("1e-11"))
        for (left, right), d in zip(law.parts, levels, strict=True)
    ]
    require(ZERO < min(q) and max(q) < CAP and sorted(q) == q, "reference levels")
    return w, sn, m, norm, q


@lru_cache(maxsize=1024)
def values(parts, m, u):
    """Release-independent g and -g' at a constant level."""

    def fn(left, x, p):
        return KK * Box.around(
            constant_h(x, m, u) ** p if left == x else F(left, x, m, u, p)
        )

    return tuple((fn(left, x, 1), fn(left, x, 3) / 2) for left, x in parts)


def separate(law, w, sn, m, norm, q):
    parts = tuple(law.parts)
    dist, H = integrated(parts, q, m)
    ref = norm * KK
    B = observed(dist, H, norm)
    logs = [
        MAG * ln(dist[ONE + t] * norm / Box.around(target_integral(ONE, ONE + t)))
        for t in law.z
    ]
    start = ip(w, B) + ip(sn, logs)
    # Signed sum of log prefixes. For negative V use the upper tangent to -exp.
    terms = [(ONE + t, MAG * v) for t, v in zip(law.z, sn, strict=True) if v]
    terms.append((BGS, 2 * w[0] * B[0] / 3))
    linear = []
    cost = []
    y = []
    for (left, r), d in zip(parts, q, strict=True):
        if left == r:
            y.append(ref * H[r])
            linear.append(E(w[2 * X.index(r) + 2] if r in X else 0))
            cost.append(-w[0] * B[0] / 3 if r == BGS else E(0))
        else:
            y.append(ref * Box.around(F(left, r, m, d)))
            linear.append(
                E(sum((w[2 * i + 1] for i, x in enumerate(X) if r <= x), ZERO))
            )
            cost.append(E(0))
    # The unit of an allocation is a log coefficient per unit of reference distance.
    credits = {}
    for x, L in sorted(terms, key=lambda e: e[0]):
        rate = L / (ref * dist[x])
        if rate.lo >= 0:
            credits[x] = rate
            continue
        require(rate.hi <= 0 or (x == BGS and w[0] == 0), "log sign")
        debit = (-rate).positive()
        for before in sorted(credits, reverse=True):
            paid = min(credits[before].lo, debit.lo)
            if paid <= 0:
                continue
            credits[before] = (credits[before] - paid).positive()
            debit = (debit - paid).positive()
            for i, (left, r) in enumerate(parts):
                if before < r <= x and left < r:
                    cost[i] += paid * y[i]
        for i, (left, r) in enumerate(parts):
            if left < r <= x:
                cost[i] += debit * y[i]
    for x, credit in credits.items():
        for i, (left, r) in enumerate(parts):
            if left < r <= x:
                linear[i] += credit
    # f_i(g) = linear_i * (g-y_i) - cost_i * log(g/y_i).
    require(all(v.lo >= -D("1e-50") for v in cost), "nonnegative debit")
    return start, [v * norm for v in linear], [v.positive() for v in cost]


def gain(parts, m, q, A, B, tol=D(".000001"), budget=400):
    """Enclose total improvement by a sum of bounds on prefix and suffix changes."""
    parts = tuple(parts)
    cache = {}

    def at(t):
        if t not in cache:
            cells = values(parts, m, t)
            cache[t] = [
                (d, b / g - a) for (g, d), a, b in zip(cells, A, B, strict=True)
            ]
        return cache[t]

    def bound(left, r, k):
        # When the cut slides left, a suffix of [0,k) is added.
        # When it slides right, a prefix of [k,n) is removed.
        lower, upper = at(left), at(r)
        added = E(0)
        g = ZERO
        for j in range(k - 1, -1, -1):
            added += lower[j][0] * upper[j][1]
            g = max(g, added.hi)
        removed = E(0)
        h = ZERO
        for j in range(k, len(q)):
            removed -= upper[j][0] * lower[j][1]
            h = max(h, removed.hi)
        # The ratio of negative derivatives is monotone in the slot index.
        # Square instead of power 3/2 for an upper bound.
        factor = ((E(LOW) + r) / (E(LOW) + left)).square()
        return ((E(r) - left) * max(g, (factor * h).hi)).hi

    todo = []
    nodes = sorted(set([ZERO, *q, CAP]))
    for left, r in zip(nodes, nodes[1:]):
        k = sum(t <= left for t in q)
        heapq.heappush(todo, (-bound(left, r, k), left, r, k))
    while len(todo) < budget and -sum(x[0] for x in todo) > tol:
        _, left, r, k = heapq.heappop(todo)
        half = (left + r) / 2
        require(left < half < r, "mesh stagnation")
        for u, v in ((left, half), (half, r)):
            heapq.heappush(todo, (-bound(u, v, k), u, v, k))
    return (sum((E(-x[0]) for x in todo), E(0)) + D("1e-45")).hi, len(todo)


def certificate(law, trial, tol=D(".000001"), budget=400):
    w, sn, m, norm, q = basis(law, trial)
    start, A, B = separate(law, w, sn, m, norm, q)
    radius = D(trial["radius"])
    require(4 <= radius <= 10, "guard")
    cap = ONE if law.cal in ("none", "fixed") else scale(law.cal, LOW, D(".025")).hi
    tail = cap * KK * Box.around(constant_h(X[-1], m, CAP))
    gap = (target_bao()[-1] - tail) * law.f / E(law.B[-1][-1]).sqrt()
    require(gap.lo >= radius, "tail guard")
    charge, n = gain(law.parts, m, q, A, B, tol, budget)
    s = start + charge
    require(s.lo > 0, "support")
    center = ip(w, target_bao())
    sampling = (quad(law.B, w) + quad(law.C, sn)) / law.f**2
    sd = (sampling + 2 * cross(law, w, sn)).sqrt()
    cost = 1 - power(E(radius))
    return dict(
        start=start.show(10),
        charge=E(charge).show(10)[1],
        cells=n,
        support=s.show(10),
        guard=cost.show(11)[1],
        sd=sd.show(9),
        fixed_margin=((center - s) / sd).show(10),
    )
