"""Small outward intervals for the pulse check. All stored endpoints are integers.
No platform math functions apart from exact integer square root are used here.
"""

from functools import lru_cache
from math import isqrt

S = 10**45


def checked(condition, reason):
    if not condition:
        raise ValueError(reason)


def scalar(x):
    if isinstance(x, Enclosure):
        return x
    if type(x) is not int:
        raise TypeError("integer or interval required")
    return Enclosure(x * S, x * S)


def ratio(n, d=1):
    checked(type(n) is int and type(d) is int and d > 0, "ratio")
    return Enclosure(n * S // d, -(-n * S // d))


class Enclosure:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        checked(type(lo) is int and type(hi) is int and lo <= hi, "endpoints")
        self.lo = lo
        self.hi = hi

    def __add__(self, x):
        x = scalar(x)
        return Enclosure(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Enclosure(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        x = scalar(x)
        a = self.lo * x.lo, self.lo * x.hi, self.hi * x.lo, self.hi * x.hi
        return Enclosure(min(a) // S, -(-max(a) // S))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = scalar(x)
        checked(x.lo > 0, "positive divisor")
        return self * Enclosure(S * S // x.hi, -(-S * S // x.lo))

    def __rtruediv__(self, x):
        return scalar(x) / self

    def __abs__(self):
        return Enclosure(
            0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi)),
            max(abs(self.lo), abs(self.hi)),
        )

    def positive(self):
        return Enclosure(max(0, self.lo), max(0, self.hi))

    def root(self):
        checked(self.lo >= 0, "sqrt")
        return Enclosure(isqrt(S * self.lo), isqrt(S * self.hi) + 1)

    def lower(self):
        return Enclosure(self.lo, self.lo)

    def upper(self):
        return Enclosure(self.hi, self.hi)

    def middle(self):
        # Display or a proposal only. Never used as an exact endpoint.
        return (self.lo + self.hi) / (2 * S)

    def display(self, places=9):
        unit = 10**places

        def fmt(v):
            return (
                ("-" if v < 0 else "")
                + str(abs(v) // unit)
                + "."
                + str(abs(v) % unit).zfill(places)
            )

        return [fmt(self.lo * unit // S), fmt(-(-self.hi * unit // S))]


def hull(a, b):
    return Enclosure(min(a.lo, b.lo), max(a.hi, b.hi))


def larger(x, y):
    return Enclosure(max(x.lo, y.lo), max(x.hi, y.hi))


def smaller(x, y):
    return -larger(-x, -y)


def arctan_inv(m):
    # Alternating series with signed remainder between consecutive sums.
    a = sum(ratio((-1) ** i, (2 * i + 1) * m ** (2 * i + 1)) for i in range(36))
    return hull(a, a + ratio(1, 73 * m**73))


PI = 16 * arctan_inv(5) - 4 * arctan_inv(239)


def series(x, sine):
    """sin or cos on [-2,2]. Bound the tail by the next term."""
    checked(abs(x).hi <= 2 * S, "trig argument")
    f = 1 if sine else 0
    term = x if sine else scalar(1)
    total = term
    m = -x * x
    for n in range(1, 23):
        term = term * m / ((2 * n + f - 1) * (2 * n + f))
        total += term
    return hull(total, total + term * m / ((45 + f) * (46 + f)))


@lru_cache(maxsize=131072)
def cos_of_pi(n, d):
    n = abs(n) % (2 * d)
    if n > d:
        n = 2 * d - n
    sign = 1
    if 2 * n > d:
        n = d - n
        sign = -1
    return sign * series(PI * ratio(n, d), False)


def sin_of_pi(n, d):
    return cos_of_pi(d - 2 * n, 2 * d)


def exp_pos(x):
    checked(0 <= x.lo and x.hi <= 16 * S, "Planck range")
    y = x / 32
    term = scalar(1)
    total = term
    for k in range(1, 32):
        term = term * y / k
        total += term
    # All terms positive and ratios at most 1/2.
    total = hull(total, total + term * y / 16)
    for _ in range(5):
        total *= total
    return total


def mass(x):
    """Gaussian probability below x. Integrate Taylor's formula for exp(-t²/2).
    Since the derivatives of exp(-u) have absolute value <=1 for u>=0,
    the integrated error is no larger than the next integrated term.
    """
    checked(abs(x).hi <= 9 * S, "CDF argument")
    m = -x * x / 2
    total = term = x
    for j in range(1, 172):
        term = term * m * (2 * j - 1) / (j * (2 * j + 1))
        total += term
    e = abs(term * m * 343 / (172 * 345))
    return ratio(1, 2) + Enclosure(total.lo - e.hi, total.hi + e.hi) / (2 * PI).root()


def normal(x):
    return hull(mass(x.lower()), mass(x.upper()))


def quantile(n, den, alpha):
    left = ratio(n - 1, den)
    r = ratio(n + 1, den)
    checked(mass(-r).hi < alpha.lo and mass(-left).lo > alpha.hi, "quantile enclosure")
    return hull(left, r)
