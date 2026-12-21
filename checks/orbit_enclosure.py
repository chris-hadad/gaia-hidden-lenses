"""Outward fixed-point checks of the specific geometry and pixel products. No orbit fit."""

from math import factorial, isqrt, sin, cos
from decimal import Decimal
from functools import lru_cache
from three_orbits import DAYS, STATES, Orbit, check, measurements

S = 10**38


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b=None):
        if b is None:
            if isinstance(a, int):
                a *= S
            else:
                n, d = Decimal(str(a)).as_integer_ratio()
                check(S % d == 0, "input decimal")
                a = n * (S // d)
            b = a
        self.lo, self.hi = a, b
        check(a <= b, "empty enclosure")

    def __add__(self, other):
        x = box(other)
        return Box(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.lo * other, self.hi * other
            return Box(min(a, b), max(a, b))
        x = box(other)
        a, b, c, d = self.lo * x.lo, self.hi * x.hi, self.lo * x.hi, self.hi * x.lo
        return Box(min(a, b, c, d) // S, -(-max(a, b, c, d) // S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = box(other)
        if v.hi < 0:
            return (-self) / (-v)
        check(v.lo > 0, "divisor contains zero")
        return self * Box((S * S) // v.hi, -(-(S * S) // v.lo))

    def __rtruediv__(self, other):
        return box(other) / self

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "integer powers")
        if n == 0:
            return Box(1)
        if n == 1:
            return self
        return (self * self) ** (n // 2) * (self if n % 2 else 1)

    def __float__(self):
        return (self.lo + self.hi) / (2 * S)

    def root(self):
        check(self.lo >= 0, "square root")
        return Box(isqrt(self.lo * S), isqrt(self.hi * S) + 1)

    def guard(self, exponent):
        return Box(self.lo - 10**exponent, self.hi + 10**exponent)

    def includes(self, x, tolerance):
        b = box(x)
        return max(b.hi - self.lo, self.hi - b.lo) < box(tolerance).lo


def box(x):
    return x if isinstance(x, Box) else Box(x)


def constant(low):
    x = box(low)
    return Box(x.lo, x.lo + 1)


PI = constant("3.14159265358979323846264338327950288419")
LN2 = constant("0.69314718055994530941723212145817656807")
K = box(".01720209895")
RAD = PI / 648000
C = box("299792.458") * 86400 / box("149597870.7")
WIDTH = 2 / (8 * LN2).root()


def sincos(theta):
    a = theta - 2 * round(float(theta) / (2 * 3.14159265)) * PI
    check(max(abs(a.lo), abs(a.hi)) < 4 * S, "trigonometric reduction")
    x = -a * a
    ss, cc = a, box(1)
    s, c = ss, cc
    for j in range(1, 31):
        cc = cc * x / ((2 * j) * (2 * j - 1))
        ss = ss * x / ((2 * j) * (2 * j + 1))
        s += ss
        c += cc
    # Taylor remainder for either series is below 4^61/61! < 1e-43.
    return s.guard(0), c.guard(0)


def unit(a):
    n = norm(a)
    return [v / n for v in a]


def norm(a):
    s = dot(a, a)
    return Box(max(0, s.lo), s.hi).root()


def dot(a, b):
    return sum(m * n for m, n in zip(a, b))


def sub(a, b):
    return [m - n for m, n in zip(a, b)]


def scale(a, n):
    return [v * n for v in a]


def add(a, b):
    return [m + n for m, n in zip(a, b)]


def basis():
    x, y = sincos(8 * PI / 180)
    u, v = sincos(5 * PI / 180)
    return [y * v, x * v, u], [-x, y, box(0)], [-y * u, -x * u, v]


class Body:
    def __init__(self, row):
        p, q, g, h, self.rho, w = map(box, row)
        view, ex, ey = basis()
        a = add(view, scale(add(scale(ex, p), scale(ey, q)), RAD))
        u = unit(a)
        self.r = add(scale(u, self.rho), [1, 0, 0])
        self.r0 = norm(self.r)
        v = add(
            [0, K, 0], scale(add(scale(ex, g), scale(ey, h)), self.rho * RAD / norm(a))
        )
        self.v = add(v, scale(u, w * K / self.r0.root() - dot(u, v)))
        self.a = 1 / (2 / self.r0 - dot(self.v, self.v) / (K * K))
        self.rate = K / (self.a**3).root()
        self.ec = 1 - self.r0 / self.a
        self.es = dot(self.r, self.v) / (K * self.a.root())
        self.e = (self.ec**2 + self.es**2).root()
        peri = self.a * (1 - self.e)
        check(
            self.e.hi < S // 4
            and peri.lo > 15 * S
            and (K * (2 / peri).root()).hi * 100 < C.lo,
            "derivative bounds",
        )
        x, y, z = self.r
        vx, vy, vz = self.v
        arm = [y * vz - z * vy, z * vx - x * vz, x * vy - y * vx]
        check((2 * arm[2]).lo > norm(arm).hi, "orbital inclination")

    def position(self, t):
        # A numerical guess is used only through its checked residual.
        m = self.rate * t
        d = float(m)
        for _ in range(6):
            d -= (
                d - float(self.ec) * sin(d) + float(self.es) * (1 - cos(d)) - float(m)
            ) / (1 - float(self.ec) * cos(d) + float(self.es) * sin(d))
        z = box(d)
        # Refine the initial binary64 guess on the fixed-point lattice. Its
        # residual, not Newton convergence, determines the final interval.
        sz, cz = sincos(z)
        trial = z - (z - self.ec * sz + self.es * (1 - cz) - m) / (
            1 - self.ec * cz + self.es * sz
        )
        mid = (trial.lo + trial.hi) // 2
        z = Box(mid, mid)
        sz, cz = sincos(z)
        err = z - self.ec * sz + self.es * (1 - cz) - m
        radius = 2 * max(abs(err.lo), abs(err.hi))
        # Kepler derivative >= 1 - eccentricity > .75.
        D = Box(z.lo - radius, z.hi + radius)
        s, c = sincos(D)
        f = 1 - self.a * (1 - c) / self.r0
        g = t - (D - s) / self.rate
        return add(scale(self.r, f), scale(self.v, g))

    def observation(self, t):
        eye = station(t)
        # An interval fixed-point iteration with a posteriori mean-value enclosure.
        u = t
        for _ in range(7):
            v = t + (self.rho - norm(sub(self.position(u), eye))) / C
            res = v - u
            radius = 2 * max(abs(res.lo), abs(res.hi))
            if radius <= 10**18:
                break
            u = Box((v.lo + v.hi) // 2, (v.lo + v.hi) // 2)
        check(radius <= 10**18, "light time")
        result = sub(self.position(Box(u.lo - radius, u.hi + radius)), eye)
        view, ex, ey = basis()
        den = RAD * dot(view, result)
        return dot(ex, result) / den, dot(ey, result) / den


def station(t):
    s, c = sincos(t * K)
    a, b = sincos((2 * PI + K) * t)
    h, g = sincos(33 * PI / 180)
    i, j = sincos(box("23.44") * PI / 180)
    return add(
        [c, s, 0],
        scale([g * b, g * a * j + h * i, h * j - g * a * i], 6371 / box("149597870.7")),
    )


@lru_cache(maxsize=1)
def tables():
    # exp(-1/128), then density on the mesh i/8. Constant error < one unit.
    base = sum((-box(1) / 128) ** k / factorial(k) for k in range(20)).guard(0)
    out = []
    f = box(".5")
    for i in range(82):
        x = box(i) / 8
        p = base ** (i * i) / (2 * PI).root()
        coef = [p, -x * p]
        for k in range(2, 24):
            coef.append((-x * coef[-1] - coef[-2]) / k)
        out.append((x, f, coef))
        f = evaluate(x + box(1) / 8, out[-1])
    return out


def evaluate(x, record):
    a, f, coef = record
    y = x - a
    check(max(abs(y.lo), abs(y.hi)) <= S // 8, "CDF range")
    total = box(0)
    for k in range(len(coef), 0, -1):
        total = (total + coef[k - 1] / k) * y
    # |phi^(24)| <= 23!!/sqrt(2 pi), hence the integrated remainder is < 1e-34.
    return (f + total).guard(5)


def cdf(x):
    if x.hi < 0:
        return 1 - cdf(-x)
    i = round(8 * float(x))
    check(0 <= i <= 81, "pixel integration")
    return evaluate(x, tables()[i])


def line(x, i):
    edges = [cdf((box(i + j) - box(".5") - x) / WIDTH) for j in range(-6, 8)]
    return sub(edges[1:], edges[:-1])


def stamp(body, t):
    xy = [body.observation(box(t) + box(j) / 8640) for j in (-1, 0, 1)]
    cx, cy = [sum(col) / 3 + box(".5") for col in zip(*xy)]
    m, n = cx.lo // S, cy.lo // S
    check((m, n) == (cx.hi // S, cy.hi // S), "pixel boundary")
    out = {}
    for x, y in xy:
        u, v = line(x, m), line(y, n)
        for j, q in enumerate(v, n - 6):
            for i, p in enumerate(u, m - 6):
                out[i, j] = out.get((i, j), 0) + q * p / 3
    return out


def scale_factor():
    # The tenth-magnitude flux conversion uses 10^(-2/5).
    low, high = 0, S
    while high - low > 1:
        mid = (low + high) // 2
        if 100 * mid**5 < S**5:
            low = mid
        else:
            high = mid
    q = line(box(0), 0)
    return 5 * Box(low, high) / dot(q, q)


def clock_check(shift):
    """Enclose all 54 changes of projected mean in the fifteen-second clock control."""
    expected = {-56, -54, -52, -48, -46, -2, 2, 4, 6}
    check(set(shift) == expected, "clock coverage")
    bodies = [Body(p) for p in STATES]
    value = scale_factor()
    errors = []
    for day in sorted(expected):
        frames = [stamp(o, day) for o in bodies]
        changed = [stamp(o, box(day) - box(15) / 86400) for o in bodies]
        keys = sorted(set().union(*frames, *changed))

        def vector(frame):
            return [frame.get(k, box(0)) * value for k in keys]

        base = [vector(f) for f in frames]
        contrasts = [sub(u, base[0]) for u in base[1:]]
        for record, earlier, origin in zip(shift[day], changed, base, strict=True):
            error = sub(vector(earlier), origin)
            for direction, actual in zip(contrasts, record, strict=True):
                x = dot(error, direction)
                check(x.includes(actual, "0.0000000004"), "clock projection")
                errors.append(
                    max(abs(x.hi - box(actual).lo), abs(x.lo - box(actual).hi))
                )
    check(len(errors) == 54, "clock entries")
    return max(errors) / S


def run():
    from brightness import products

    bodies = [Body(p) for p in STATES]
    control = [Orbit(p) for p in STATES]
    dates = measurements()
    value = scale_factor()
    errors = []
    smallest = S
    for day, expect in zip(DAYS, dates):
        h = [stamp(a, day) for a in bodies]
        keys = sorted(set().union(*h))
        images = [[z.get(k, box(0)) * value for k in keys] for z in h]
        a, b = [sub(z, images[0]) for z in images[1:]]
        gram = dot(a, a), dot(b, b), dot(a, b)
        check(
            all(x.includes(y, "0.0000000004") for x, y in zip(gram, expect)),
            "Gram disagreement",
        )
        errors.extend(
            max(abs(q.hi - box(y).lo), abs(q.lo - box(y).hi))
            for q, y in zip(gram, expect)
        )
        if day in {-56, -54, -52, -48, -46, -2, 2, 4, 6}:
            sample = products(day, control)
            for signs, vector in zip(sample, images):
                check(
                    all(
                        dot(vector, contrast).includes(v, "0.00000001")
                        for v, contrast in zip(signs, (a, b))
                    ),
                    "brightness projection",
                )
            for i, delta in enumerate((a, b)):
                smallest = min(
                    smallest, (-dot(images[0], delta)).lo, dot(images[i + 1], delta).lo
                )
            if day in {-56, -54, 2}:
                smallest = min(
                    smallest, dot(images[1], sub(a, b)).lo, dot(images[2], sub(b, a)).lo
                )
    check(smallest > S // 10000, "brightness signs")
    loc = [o.observation(box(365)) for o in bodies]
    check(
        norm(sub(loc[1], loc[2])).hi < S // 1000000
        and norm(sub(loc[0], loc[1])).lo > 2099 * S // 100,
        "return separation",
    )
    return dict(
        dates=len(dates),
        maximum_bound=max(errors) / S,
        margin_lower=smallest / S,
        return_diameter=norm(sub(loc[1], loc[2])).hi / S,
    )


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
