"""Feasible controls for nonlinear, calibrated and window experiments. No fit to data."""

from dataclasses import dataclass
from functools import cached_property

from analytic import D, ONE, ZERO, M0, R, BGS, require
from bounds import Box, mv, norm, power
from geometry import chain, matrix_at, history
from linear import linear
from measure import covariance

B0 = D(".02244")
EXTRAS = ("P", "R05", "T05", "R10", "T10", "R20", "T20")
CALIB = ("matter", "joint", "same-fixed")


def diagadd(S, extra):
    a, b = len(S), len(extra)
    return [list(r) + [ZERO] * b for r in S] + [[ZERO] * a + list(r) for r in extra]


def scale(m, b):
    a = (D(".23") * (m / M0).ln() + D(".13") * (b / B0).ln()).exp()
    # Rational exponent identity, x^100=(m/M0)^23*(b/B0)^13.
    from fractions import Fraction

    lo, hi = a - D("1e-38"), a + D("1e-38")
    expected = (Fraction(m) / Fraction(M0)) ** 23 * (Fraction(b) / Fraction(B0)) ** 13
    require(Fraction(lo) ** 100 < expected < Fraction(hi) ** 100, "ruler")
    return Box(lo, hi)


def cmb():
    s = Box.exact(".49")
    return [
        [Box.exact(".0000012217") / s.square(), Box.exact("-.000000042219") / s],
        [Box.exact("-.000000042219") / s, D(".0000000098960")],
    ]


@dataclass
class Trial:
    bgs: bool = True
    extra: str = "none"
    sd: str = "0"
    kind: str = "ideal"
    metric: str = "release"
    boost: str = "1"
    p_sd: str = "0"

    def __post_init__(self):
        require(
            self.extra in ("none", "exact-P") + CALIB + EXTRAS, "unknown comparison"
        )
        require(self.kind in ("ideal", "overlap", "shifted"), "kernel")
        require((self.extra in EXTRAS + ("matter",)) == (D(self.sd) > 0), "noise")
        self.z = D("0." + self.extra[1:]) if self.extra in EXTRAS[1:] else ZERO
        self.is_joint = self.extra in ("joint", "same-fixed")
        self.has_m = self.extra in CALIB
        self.dual = D(self.p_sd) > 0
        require(not self.dual or self.has_m, "two controls")
        self.origin = self.extra in ("P", "exact-P") or self.dual
        plain, A, _ = linear(self.kind, self.metric)
        nodes = {t.b for t in plain if t.point}
        if self.z:
            nodes.add(1 + self.z)
        if self.bgs:
            nodes.add(BGS)
        self.cells = chain(sorted(nodes), self.origin)
        self.n = len(self.cells)
        # Split only the first cell. Its subintegrals retain the old coefficient.
        pad = self.n - len(plain)
        self.rows = []
        for row in A:
            new = [row[0] if not t.point else 0 for t in self.cells[:pad]] + row
            self.rows.append(new)
        if self.bgs:
            self.iv = self.cells.index(
                next(a for a in self.cells if a.point and a.b == BGS)
            )
            self.low = matrix_at(self.cells, BGS, "M")
        if self.extra in EXTRAS:
            self.obs = matrix_at(
                self.cells, 1 + self.z, "M" if self.extra.startswith("T") else "H"
            )
            # Use K times an absolute measurement. K is a fixed unit, even for a ruler stress.
            if self.extra.startswith("T"):
                self.obs = [Box.exact(v) / self.z for v in self.obs]

    def vector(self, g, m, b):
        y = mv(self.rows, g)
        if self.bgs:
            L = mv([self.low], g)[0]
            y.insert(0, ((BGS - 1) * L.square() * g[self.iv]).cbrt())
        if self.extra == "joint":
            coeff = scale(m, b)
            y = [v * coeff for v in y]
        if self.extra in EXTRAS:
            y += mv([self.obs], g)
        if self.dual:
            y.append(g[0])
        if self.has_m:
            y.append(Box.exact(m))
        if self.is_joint:
            y.append(Box.exact(b))
        return y

    @cached_property
    def y(self):
        return self.vector([a.target() for a in self.cells], M0, B0)

    @cached_property
    def S(self):
        sig = [
            [Box.exact(v) / D(self.boost) ** 2 for v in row]
            for row in covariance(self.metric, self.bgs)
        ]
        if self.extra in EXTRAS:
            sig = diagadd(sig, [[(self.y[-1] * D(self.sd)).square()]])
        if self.dual:
            sig = diagadd(sig, [[(self.cells[0].target() * D(self.p_sd)).square()]])
        if self.extra == "matter":
            sig = diagadd(sig, [[D(self.sd) ** 2]])
        if self.is_joint:
            sig = diagadd(sig, cmb())
        return sig

    def check(self, up, m, b, q, lo, hi, constant=False):
        require(lo <= m <= hi and D(".020") <= b <= D(".025"), "calibration range")
        require(self.is_joint or b == B0, "spurious nuisance")
        require(not constant or len(set(q)) == 1, "constant")
        if self.extra == "exact-P":
            require(q[0] == ONE - m - R, "exact origin")
        vec = self.vector(history(self.cells, m, q, up), m, b)
        diff = [a - t for a, t in zip(vec, self.y, strict=True)]
        d = norm(self.S, diff)
        return dict(
            upper=d.show(10),
            power_cap=power(d).show(10),
            m=str(m),
            b=str(b),
            q=[str(x) for x in q],
        )


def reconstruct(row):
    t = Trial(
        p_sd=row.get("p_sd", "0"),
        **{k: row[k] for k in ("bgs", "extra", "sd", "kind", "metric", "boost")},
    )
    rec = t.check(
        row["up"],
        D(row["m"]),
        D(row["b"]),
        list(map(D, row["q"])),
        D(row["lo"]),
        D(row["hi"]),
        row["constant"],
    )
    require(all(row[k] == v for k, v in rec.items()), "witness mismatch")
    return t
