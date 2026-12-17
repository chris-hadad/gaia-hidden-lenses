"""Finite chain of integrals and point values. Discovery is separate from certification."""

from dataclasses import dataclass

from analytic import (
    ONE,
    D,
    ZERO,
    K,
    constant_h,
    target_h,
    target_integral,
    F,
    require,
)
from bounds import Box, mv, ip, norm, quad


@dataclass(frozen=True)
class Atom:
    a: D
    b: D

    @property
    def point(self):
        return self.a == self.b

    def target(self):
        val = target_h(self.b) if self.point else target_integral(self.a, self.b)
        return Box.around(K, D("1e-55")) * Box.around(val)

    def g(self, m, c, p=1):
        require(
            ZERO <= c <= 1000 and ZERO <= m <= 1 and ZERO < p <= 3, "positive history"
        )
        val = (
            constant_h(self.b, m, c) ** p if self.point else F(self.a, self.b, m, c, p)
        )
        # p=3 is -2 times g' with respect to this atom's effective density.
        return Box.around(K, D("1e-55")) * Box.around(val)


def chain(nodes, with_origin=False):
    cells = [Atom(ONE, ONE)] if with_origin else []
    left = ONE
    for x in nodes:
        require(left < x, "redshift order")
        cells.extend([Atom(left, x), Atom(x, x)])
        left = x
    return tuple(cells)


def matrix_at(cells, x, kind):
    require(kind in ("M", "H") and Atom(x, x) in cells, "coordinate")
    return [
        int(t.point and t.b == x if kind == "H" else not t.point and t.b <= x)
        for t in cells
    ]


def ideal(cells, nodes):
    return [matrix_at(cells, x, k) for x in nodes for k in ("M", "H")]


def valid(cells, m, q, up):
    require(
        ZERO <= m <= 1 and len(q) == len(cells) and all(ZERO <= v <= 1000 for v in q),
        "domain",
    )
    require(all((x <= y if up else x >= y) for x, y in zip(q, q[1:])), "monotonicity")
    require(
        all(a.b <= b.a and not (a.point and a == b) for a, b in zip(cells, cells[1:])),
        "atom order",
    )


def history(cells, m, q, up):
    valid(cells, m, q, up)
    return [t.g(m, c) for t, c in zip(cells, q, strict=True)]


def support_up(cells, m, knots, weights):
    """Upper bound a linear score over *all* rising histories. No optimizer needed."""
    valid(cells, m, knots, True)
    require(len(weights) == len(cells), "weights")
    coeff = Box.exact(weights[-1])
    offset = Box.exact(0)
    for j in range(len(cells) - 1, 0, -1):
        left, r, c = cells[j - 1], cells[j], knots[j]
        # g_r as a function of g_l is increasing and concave.
        slope = r.g(m, c, 3) / left.g(m, c, 3)
        intercept = r.g(m, c) - slope * left.g(m, c)
        use = coeff.positive()
        offset += use * intercept
        coeff = weights[j - 1] + use * slope
    return offset + coeff.positive() * cells[0].g(m, ZERO)


def certificate(cells, A, S, m, q, w, y=None):
    """w is in observed coordinates. Its components and the witness are exact input strings."""
    f = history(cells, m, q, True)
    if y is None:
        y = mv(A, [t.target() for t in cells])
    diff = [a - b for a, b in zip(y, mv(A, f), strict=True)]
    upper = norm(S, diff)
    wt = mv(zip(*A, strict=True), w)
    sup = support_up(cells, m, q, wt)
    sd = quad(S, w).sqrt()
    require(sd.lo > 0, "zero score")
    margin = (ip(w, y) - sup) / sd
    require(margin.lo <= upper.hi and ip(wt, f).lo <= sup.hi, "inconsistent bound")
    return dict(
        feasible=upper, margin=margin, score_sd=sd, support=sup, target_score=ip(w, y)
    )
