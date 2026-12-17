"""Small outward intervals. Exact input decimals, analytic quadrature allowance, interval algebra."""

from dataclasses import dataclass
from decimal import ROUND_FLOOR, ROUND_CEILING

from analytic import D, dec, require, cdf, Z95, NEED

INTEGRAL_PAD = D("1e-23")
NORMAL_PAD = D("1e-28")
ZPAD = D("1e-25")


@dataclass(frozen=True)
class Box:
    lo: D
    hi: D

    def __post_init__(self):
        require(
            self.lo.is_finite() and self.hi.is_finite() and self.lo <= self.hi,
            "interval",
        )

    @staticmethod
    def exact(x):
        return x if isinstance(x, Box) else Box(dec(x), dec(x))

    @staticmethod
    def around(x, r=INTEGRAL_PAD):
        return Box((x - r).next_minus(), (x + r).next_plus())

    def __add__(self, v):
        v = Box.exact(v)
        return Box((self.lo + v.lo).next_minus(), (self.hi + v.hi).next_plus())

    __radd__ = __add__

    def __neg__(self):
        return Box(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, v):
        return self + (-Box.exact(v))

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        v = Box.exact(v)
        terms = [a * b for a in (self.lo, self.hi) for b in (v.lo, v.hi)]
        return Box(min(terms).next_minus(), max(terms).next_plus())

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = Box.exact(v)
        require(v.lo > 0 or v.hi < 0, "zero crossing")
        return self * Box((1 / v.hi).next_minus(), (1 / v.lo).next_plus())

    def __rtruediv__(self, v):
        return Box.exact(v) / self

    def sqrt(self):
        require(self.hi >= 0, "negative square")
        return Box(max(self.lo, D(0)).sqrt().next_minus(), self.hi.sqrt().next_plus())

    def square(self):
        t = self * self
        return Box(max(D(0), t.lo), t.hi)

    def cbrt(self):
        require(self.lo > 0, "positive cube root")
        # Use Decimal for a proposal. Compare cubes exactly by integer arithmetic.
        from fractions import Fraction

        a, b = ((v.ln() / 3).exp() for v in (self.lo, self.hi))
        lo, hi = (a - D("1e-45")).next_minus(), (b + D("1e-45")).next_plus()
        require(
            Fraction(lo) ** 3 < Fraction(self.lo)
            and Fraction(hi) ** 3 > Fraction(self.hi),
            "cube root",
        )
        return Box(lo, hi)

    def positive(self):
        return Box(max(self.lo, D(0)), max(self.hi, D(0)))

    def show(self, digits=10):
        unit = D(1).scaleb(-digits)
        return [
            str(self.lo.quantize(unit, rounding=ROUND_FLOOR)),
            str(self.hi.quantize(unit, rounding=ROUND_CEILING)),
        ]


def ip(a, b):
    return sum((Box.exact(x) * y for x, y in zip(a, b, strict=True)), Box.exact(0))


def mv(a, b):
    return [ip(row, b) for row in a]


def quad(a, x):
    return ip(x, mv(a, x))


def solve(a, b):
    """Outward elimination for a small positive definite covariance, no row pivot."""
    n = len(b)
    work = [
        [Box.exact(v) for v in row] + [Box.exact(y)]
        for row, y in zip(a, b, strict=True)
    ]
    require(all(len(row) == n + 1 for row in work), "matrix shape")
    for i in range(n):
        d = work[i][i]
        require(d.lo > 0, "pivot")
        work[i] = [v / d for v in work[i]]
        for j in range(n):
            if i == j:
                continue
            factor = work[j][i]
            work[j] = [v - factor * r for v, r in zip(work[j], work[i], strict=True)]
    return [row[n] for row in work]


def norm(a, x):
    return ip(x, solve(a, x)).sqrt()


def prob(x):
    x = Box.exact(x)
    return Box(
        max(D(0), (cdf(x.lo) - NORMAL_PAD).next_minus()),
        min(D(1), (cdf(x.hi) + NORMAL_PAD).next_plus()),
    )


def power(d):
    return prob(Box.exact(d) - Box.around(Z95, ZPAD))


def price(d):
    d = Box.exact(d)
    require(d.lo > 0, "unpriced zero distance")
    return Box.around(NEED, ZPAD) / d
