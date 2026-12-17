"""Linear experiments. Check proposed histories and scores in the measurement coordinates."""

from analytic import (
    D,
    M0,
    X,
    ONE,
    K,
    Z95,
    dec,
    require,
    qt,
    base,
    integrate,
    target_integral,
    target_h,
)
from bounds import Box, ip, mv, norm, power, price, ZPAD, INTEGRAL_PAD
from geometry import chain, ideal, matrix_at, certificate
from measure import covariance

JOIN = D("1.5")
SHIFT = D(".008")
HI = D(".005")
TOP = M0 + SHIFT
START = qt(JOIN) - SHIFT * JOIN**3


def early(x, a):
    return 1 / (base(x, TOP) + START + a * (JOIN - x)).sqrt()


def mismatch(a):
    return integrate(lambda x: early(x, a), ONE, JOIN) - target_integral(ONE, JOIN)


def first_match():
    a = D("0.0016193462262731244")
    margin = D("1e-12")

    # Two quadrature errors and room for the subtraction and join constant.
    def difference(x):
        return Box.around(mismatch(x), 3 * INTEGRAL_PAD)

    require(
        difference(a - margin).lo > D("4.5e-14")
        and difference(a + margin).hi < -D("4.5e-14"),
        "prefix root",
    )
    require(
        difference(D(0)).lo > D(".00007393") and difference(HI).hi < -D(".00015417"),
        "smoothing bracket",
    )
    require(qt(D("3.4")) - SHIFT * D("3.4") ** 3 > D(".01190"), "decreasing tail")
    return {
        "join": str(JOIN),
        "slope": str(a),
        "radius": str(margin),
        "prefix_signs": [str(mismatch(D(0))), str(mismatch(HI))],
    }


FLOORS = (D(".28"), D(".288"), D(".30"))
KINDS = ("ideal", "contrasts", "overlap", "shifted")


def linear(kind, metric="release"):
    require(kind in KINDS, "case")
    S = covariance(metric)
    cells = chain(X)
    A = ideal(cells, X)
    if kind == "contrasts":
        T = [
            [int(i == j) - int(i % 2 == 0 and j == i - 2) for j in range(12)]
            for i in range(1, 12)
        ]

        def multiply(left, right):
            return [
                [
                    sum(a * b for a, b in zip(u, v, strict=True))
                    for v in zip(*right, strict=True)
                ]
                for u in left
            ]

        A = multiply(T, A)
        S = multiply(multiply(T, S), list(zip(*T, strict=True)))
    if kind in ("overlap", "shifted"):
        low = D("1.400") if kind == "overlap" else D("1.390")
        shared = D("1.608")
        last = D("1.804")
        nodes = (low, X[0], shared, X[1], last, *X[2:])
        cells = chain(nodes)
        A = ideal(cells, X)
        for i, (support, num, den) in enumerate(
            [
                ((low, X[0], shared), (49, 104, 55), 208),
                ((shared, X[1], last), (1, 2, 1), 4),
            ]
        ):
            for j, k in enumerate(("M", "H")):
                matrix = [matrix_at(cells, x, k) for x in support]
                terms = [
                    sum(v * u for v, u in zip(col, num, strict=True))
                    for col in zip(*matrix, strict=True)
                ]
                A[2 * i + j] = [Box.exact(x) / den if x else 0 for x in terms]
    return cells, A, S


def margins(rec):
    # All threshold arithmetic is unrounded until this last reporting step.
    sd = rec["score_sd"]
    alpha = Box.around(Z95, ZPAD)
    threshold = (rec["support"] + sd * alpha).show(15)[1]
    achieved = (rec["target_score"] - D(threshold)) / sd
    p = power(rec["feasible"])
    from bounds import prob

    lo = prob(achieved).lo
    bracket = Box(rec["margin"].lo, rec["feasible"].hi)
    require(
        bracket.lo > 0 and bracket.hi - bracket.lo < D(".01"), "wide linear bracket"
    )
    return dict(
        distance=bracket.show(10),
        power=Box(lo, p.hi).show(10),
        improve=price(bracket).show(9),
        score_sd=sd.show(12),
        threshold=threshold,
        support=rec["support"].show(13),
        target_score=rec["target_score"].show(13),
    )


def rising(kind, metric, m, q, w):
    cells, A, S = linear(kind, metric)
    q, w = tuple(map(dec, q)), tuple(map(dec, w))
    rec = certificate(cells, A, S, m, q, w)
    return dict(
        case=kind,
        metric=metric,
        m=str(m),
        q=list(map(str, q)),
        w=list(map(str, w)),
        **margins(rec),
    )


def shifted_copy(kind):
    """Re-evaluate the *old*, piecewise .308 copy, including its bracketed exact root."""

    cells, A, S = linear(kind)
    delta = []
    for t in cells:
        if t.a >= JOIN:
            delta.append(Box.exact(0))
            continue
        b = min(JOIN, t.b)
        v = []
        for sign in (-1, 1):
            a = D("0.0016193462262731244") + sign * D("1e-12")
            val = (
                early(b, a) - target_h(b)
                if t.point
                else (
                    integrate(lambda x: early(x, a), t.a, b) - target_integral(t.a, b)
                )
            )
            v.append(Box.around(val, D("1e-21")))
        delta.append(Box(v[1].lo, v[0].hi) * Box.around(K))
    y = mv(A, delta)
    return dict(
        m=str(D(".30") + SHIFT),
        delta=[v.show(9) for v in y],
        distance=norm(S, y).show(9),
    )


def exact_window(kind, m, q):
    """Lift an approximate solution through an exact linear right inverse in observable space."""
    cells, A, S = linear(kind)
    q = tuple(map(dec, q))
    sep = min(a - b for a, b in zip(q, q[1:]))
    eps = min(D(".000001"), sep / 4, q[-1] / 4)
    require(eps > 0, "window order")
    g = [a.g(m, c) for a, c in zip(cells, q, strict=True)]
    y = mv(A, [t.target() for t in cells])
    diff = [a - b for a, b in zip(y, mv(A, g), strict=True)]
    # In redshift order, the columns of the six central nodes and their
    # immediately preceding cells form a lower triangular observed square.
    order = [j for j, a in enumerate(cells) if a.b in X]
    require(len(order) == len(A), "pivots")
    correction = [Box.exact(0)] * len(cells)
    sizes = []
    for i, j in enumerate(order):
        require(
            all(Box.exact(A[i][k]) == Box.exact(0) for k in order[i + 1 :]),
            "structural zero",
        )
        correction[j] = (diff[i] - ip(A[i], correction)) / A[i][j]
        sizes.append(max(abs(correction[j].lo), abs(correction[j].hi)))
    slack = []
    for a, c, v, d in zip(cells, q, g, correction, strict=True):
        slack.extend([(v + d - a.g(m, c + eps)).lo, (a.g(m, c - eps) - v - d).lo])
    require(min(slack) > 0, "failed right inverse")
    return dict(
        case=kind,
        m=str(m),
        q=list(map(str, q)),
        radius=str(eps),
        min_slack=str(min(slack)),
        max_correction=str(max(sizes)),
        old_copy=shifted_copy(kind),
    )
