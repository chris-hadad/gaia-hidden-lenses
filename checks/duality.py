"""Upper bound the best test of a union using two actual rival means and Gaussian tilting."""

from analytic import ZERO, D, require
from bounds import Box, ip, solve, prob
from geometry import history
from variants import reconstruct

ALPHA = D(".05")


def geometry(rows):
    directions = []
    for row in rows:
        t = reconstruct(row)
        require(
            D(row["m"]) >= D(".288") and row["bgs"] and "p_sd" in row, "pair membership"
        )
        q = list(map(D, row["q"]))
        m, b = D(row["m"]), D(row["b"])
        v = t.vector(history(t.cells, m, q, row["up"]), m, b)
        directions.append([s - r for s, r in zip(v, t.y, strict=True)])
    require(
        len(rows) == 2
        and rows[0]["up"]
        and not rows[1]["up"]
        and all(
            rows[0][k] == rows[1][k]
            for k in ("extra", "sd", "kind", "metric", "boost", "p_sd")
        ),
        "pair",
    )
    d1, d2 = directions
    u1, u2 = solve(t.S, d1), solve(t.S, d2)
    a, b = ip(d1, u1).sqrt(), ip(d2, u2).sqrt()
    r = ip(d1, u2) / (a * b)
    require(-1 < r.lo <= r.hi < 1, "singular pair")
    return a, b, r


def exponential(x):
    return Box(x.lo.exp().next_minus(), x.hi.exp().next_plus())


def logarithm(x):
    require(x.lo > 0, "positive logarithm")
    return Box(x.lo.ln().next_minus(), x.hi.ln().next_plus())


def dual(a, b, r, l1, l2, n=160):
    # x=exp(k z). Both likelihoods are concave in x for fixed second independent normal.
    # Integrate a piecewise affine upper envelope of the convex positive part.
    k = D(4)
    w = b * r
    c = b * (1 - r.square()).sqrt()
    require(
        0 < a.lo <= a.hi <= k and 0 < w.lo <= w.hi <= k and l1 > 0 and l2 > 0,
        "curvature",
    )

    def point(z):
        left = 1 - l1 * exponential(a * z - a.square() / 2)
        if left.hi <= 0:
            return ZERO
        if left.lo <= 0:
            return left.hi
        t = (logarithm(left / l2) + b.square() / 2 - w * z) / c
        return (
            left * prob(t) - l2 * exponential(w * z - w.square() / 2) * prob(t - c)
        ).hi

    require(
        point(D(3)) == 0 and (l1 * exponential(a * 3 - a.square() / 2)).lo >= 1,
        "upper tail",
    )
    value = prob(-7)
    pref = exponential(Box.exact(k * k / 2))
    x0, g0, p0, t0 = (
        exponential(Box.exact(-7 * k)),
        point(D(-7)),
        prob(-7),
        prob(-7 - k),
    )
    for i in range(1, n + 1):
        z = D(-7) + D(10) * i / n
        x1, g1, p1, t1 = exponential(Box.exact(k * z)), point(z), prob(z), prob(z - k)
        prob_bin = p1 - p0
        rhs = (pref * (t1 - t0) - x0 * prob_bin) / (x1 - x0)
        value += (prob_bin - rhs) * g0 + rhs * g1
        x0, g0, p0, t0 = x1, g1, p1, t1
    return (value + ALPHA * (l1 + l2)).hi


def bound(name, p_sd, rows=None, multipliers=None):
    require(rows and multipliers, "supply witnesses and likelihood weights")
    require(
        all(
            r["p_sd"] == p_sd
            and r["extra"] == ("joint" if name == "joint" else "matter")
            and r["sd"] == ("0" if name == "joint" else name)
            for r in rows
        ),
        "experiment",
    )
    a, b, r = geometry(rows)
    ls = list(map(D, multipliers))
    worst = dual(a, b, r, *ls)
    return dict(
        name=name,
        p_sd=p_sd,
        rows=rows,
        multipliers=list(map(str, ls)),
        correlation=r.show(9),
        joint_upper=Box.exact(worst).show(9)[1],
    )
