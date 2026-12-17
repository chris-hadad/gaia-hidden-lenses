"""Verify ordered witnesses and Gaussian distances with no optimizer or data fitting."""

from fractions import Fraction as Q
from functools import lru_cache

from analytic import (
    BGS,
    D,
    F,
    K,
    M0,
    ONE,
    X,
    ZERO,
    constant_h,
    require,
    target_h,
    target_integral,
)
from bounds import Box, ip, power, price
from measure import covariance

E = Box.exact
B0 = D(".02244")
KK = Box.around(K, D("1e-55"))


def ln(x):
    x = E(x)
    require(x.lo > 0, "logarithm")
    return Box(x.lo.ln().next_minus(), x.hi.ln().next_plus())


def exp(x):
    x = E(x)
    return Box(x.lo.exp().next_minus(), x.hi.exp().next_plus())


MAG = 5 / ln(10)


def multiplier(cal, m, b):
    return (
        exp(D(".23") * ln(E(m) / M0) + D(".13") * ln(E(b) / B0))
        if cal == "shared"
        else E(1)
    )


def matrix(cal, sigma=D(".00225")):
    if cal == "matter":
        return [[E(sigma).square()]]
    if cal in ("pair", "shared"):
        g = E(".49")
        c = D("-42.219e-9") / g
        return [[D("1221.7e-9") / g.square(), c], [c, E("9.896e-9")]]
    require(cal in ("none", "fixed"), "calibration")
    return []


def shape(z):
    require(
        0 < z[0] <= z[-1] <= D("2.4") and all(v < w for v, w in zip(z, z[1:])),
        "node order",
    )
    nodes = sorted(set((BGS, *X, *(ONE + t for t in z))))
    parts = []
    for left, r in zip([ONE] + nodes[:-1], nodes, strict=True):
        parts.append((left, r))
        if r in (BGS, *X):
            parts.append((r, r))
    return parts


def integrated(parts, q, m):
    require(len(q) == len(parts) and all(ZERO <= u <= 10 for u in q), "physical levels")
    dist = {}
    height = {}
    val = E(0)
    for (left, r), u in zip(parts, q, strict=True):
        if left == r:
            height[r] = Box.around(constant_h(r, m, u))
        else:
            val += Box.around(F(left, r, m, u))
            dist[r] = val
    return dist, height


def observed(dist, height, factor=1):
    ans = [((BGS - 1) * dist[BGS].square() * height[BGS]).cbrt()]
    for x in X:
        ans.extend([dist[x], height[x]])
    return [v * KK * factor for v in ans]


@lru_cache(None)
def target_bao():
    return observed(
        {x: Box.around(target_integral(ONE, x)) for x in (BGS, *X)},
        {x: Box.around(target_h(x)) for x in (BGS, *X)},
    )


def deltas(z, m, b, cal, dist, height):
    y = observed(dist, height, multiplier(cal, m, b))
    g = [MAG * ln(dist[ONE + t] / Box.around(target_integral(ONE, ONE + t))) for t in z]
    return (
        [v - w for v, w in zip(y, target_bao())],
        g,
        [E(m) - M0, E(b) - B0][: len(matrix(cal))],
    )


def trend(z):
    return [ln(ONE + t) / ln("3.4") for t in z]


def cross(law, acoustic, candle):
    """Covariance of two raw scores under the specified rank-one stress."""
    if not law.rho:
        return E(0)
    j = law.j
    b = [E(r[0]) for r in law.B]
    s = [E(r[0]) - r[j] for r in law.C]
    return (
        law.rho
        * ip(b, acoustic)
        * ip(s, candle)
        / (b[0] * (s[0] - s[j])).sqrt()
        / law.f**2
    )


@lru_cache(maxsize=64)
def precision(C):
    """Exact rational elimination, positive leading minors, then outward conversion."""
    n = len(C)
    require(
        n > 0 and all(tuple(r) == c for r, c in zip(C, zip(*C), strict=True)),
        "symmetric",
    )
    W = [[Q(t) for t in row] + [Q(i == j) for j in range(n)] for i, row in enumerate(C)]
    for i in range(n):
        p = W[i][i]
        require(p > 0, "positive pivot")
        W[i] = [t / p for t in W[i]]
        for j in range(n):
            if i == j or W[j][i] == 0:
                continue
            h = W[j][i]
            W[j] = [t - h * g for t, g in zip(W[j], W[i])]
    ans = []
    for i, row in enumerate(W):
        require(row[:n] == [int(i == j) for j in range(n)], "elimination")
        ans.append(
            [
                (j, E(D(v.numerator)) / D(v.denominator))
                for j, v in enumerate(row[n:])
                if v
            ]
        )
    return ans


def apply(P, v):
    return [sum((w * v[j] for j, w in row), E(0)) for row in P]


def combine(x, y, d):
    return [u + d * v for u, v in zip(x, y, strict=True)]


def unit(n, i):
    return [E(int(i == j)) for j in range(n)]


class Law:
    """Order is V, pairs, knots, optional physical calibration and optional absolute reading."""

    def __init__(self, z, C, c):
        self.case = c
        self.f = D(c["f"])
        self.floor = D(c["floor"])
        self.cal = c["cal"]
        self.rho = D(c["rho"])
        self.eps = D(c["eps"])
        self.bias = c["bias"]
        self.offset = c["offset"]
        self.anchor = D(c["anchor"])
        self.matter_sd = D(c["matter_sd"])
        require(
            self.floor in (D(".28"), D(".288"))
            and self.f > 0
            and self.matter_sd > 0
            and abs(self.rho) < 1
            and self.eps >= 0
            and self.anchor >= 0
            and all(type(c[k]) is bool for k in ("bgs", "boost", "offset")),
            "design",
        )
        require(
            c["response"] in ("knot", "average")
            and self.bias in ("none", "step", "tilt", "box", "free"),
            "variant",
        )
        self.boost = self.f if c["boost"] else ONE
        self.B = covariance(c["metric"], c["bgs"])
        self.h = len(self.B)
        indices = c["subset"] or list(range(len(z)))
        require(
            indices == sorted(set(indices))
            and 0 <= min(indices) <= max(indices) < len(z),
            "subset",
        )
        self.z = [z[i] for i in indices]
        self.n = len(self.z)
        self.C = [[C[i][j] for j in indices] for i in indices]
        self.j = min(
            range(self.n), key=lambda i: (abs(self.z[i] - D(".510")), self.z[i])
        )
        require(not self.rho or (self.j and self.h == 13), "correlation selectors")
        self.U = matrix(self.cal, self.matter_sd)
        self.u = (
            [E(0)] * self.h
            + [E(1)] * self.n
            + [E(0)] * (len(self.U) + int(bool(self.anchor)))
        )
        self.g = len(self.u)
        self.pb = precision(tuple(map(tuple, self.B)))
        self.pc = precision(tuple(map(tuple, self.C)))
        knots = self.z
        if c["response"] == "average":
            knots = sorted(
                set(
                    knots
                    + [(s + t) / 2 for s, t in zip([ZERO] + knots, knots + [D("2.4")])]
                )
            )
        self.knots = knots
        self.parts = shape(sorted(set(knots + ([D(".05")] if self.anchor else []))))
        self.e = self.inverse(self.u) if self.offset else None

    def inverse(self, v):
        """Full precision with a rank-one cross block. Both whitened coordinates are corrected."""
        require(len(v) == self.g, "vector")
        i, j = self.h, self.h + self.n
        B, C, u = v[:i], v[i:j], v[j:]
        left = apply(self.pb, B)
        right = apply(self.pc, C)
        if self.rho:
            b = E(self.B[0][0]).sqrt()
            sn = E(self.C[0][0] + self.C[self.j][self.j] - 2 * self.C[0][self.j]).sqrt()
            x = B[0] / b
            y = (C[0] - C[self.j]) / sn
            k = E(self.rho) / (1 - self.rho**2)
            left[0] += k * (self.rho * x - y) / b
            extra = k * (self.rho * y - x) / sn
            right[0] += extra
            right[self.j] -= extra
        ans = [t * self.f**2 for t in left + right]
        if self.U:
            from bounds import solve

            ans.extend(t * self.boost**2 for t in solve(self.U, u[: len(self.U)]))
        if self.anchor:
            ans.append(u[-1] / self.anchor**2)
        return ans

    def bias_vector(self, v):
        bias = list(map(D, v))
        require(all(abs(t) <= 2 * self.eps for t in bias), "two bias endpoints")
        if self.bias in ("none", "free"):
            require(not bias, "no finite bias")
            return [E(0)] * self.n
        if self.bias == "box":
            require(len(bias) == self.n, "per-bin")
            return list(map(E, bias))
        require(len(bias) == 1, "single coefficient")
        h = (
            trend(self.z)
            if self.bias == "tilt"
            else [E(int(t <= D(".1"))) for t in self.z]
        )
        return [t * bias[0] for t in h]

    def residual(self, r):
        m, b = D(r["m"]), D(r["b"])
        q = list(map(D, r["q"]))
        require(
            self.floor <= m <= D(".31")
            and D(".02") <= b <= D(".025")
            and (self.cal != "fixed" or m == M0)
            and (len(self.U) == 2 or b == B0),
            "density bounds",
        )
        require(
            type(r["up"]) is bool
            and all((u <= v if r["up"] else u >= v) for u, v in zip(q, q[1:])),
            "order",
        )
        dist, height = integrated(self.parts, q, m)
        B, Y, U = deltas(self.knots, m, b, self.cal, dist, height)
        if self.case["response"] == "average":
            # Include distinct midpoints once even when two windows share them.
            original = dict(zip(self.knots, Y, strict=True))
            Y = [
                (original[(lo + z) / 2] + 2 * original[z] + original[(hi + z) / 2]) / 4
                for lo, z, hi in zip(
                    [ZERO] + self.z[:-1], self.z, self.z[1:] + [D("2.4")], strict=True
                )
            ]
        V = B[-self.h :] + combine(Y, self.bias_vector(r["bias"]), ONE) + U
        if self.anchor:
            s = D("1.05")
            V.append(dist[s] / Box.around(target_integral(ONE, s)) - 1)
        return V

    def projected(self, v):
        p = self.inverse(v)
        adj = E(0)
        if self.offset:
            adj = -ip(self.u, p) / ip(self.u, self.e)
            p = combine(p, self.e, adj)
            v = combine(v, self.u, adj)
        if self.bias == "free":
            require(self.offset, "free trend plus offset")
            T = [E(0)] * self.h + trend(self.z) + [E(0)] * (self.g - self.n - self.h)
            T = combine(T, self.u, -ip(T, self.e) / ip(self.u, self.e))
            L = self.inverse(T)
            val = -ip(T, p) / ip(T, L)
            p = combine(p, L, val)
            v = combine(v, T, val)
        distance = ip(v, p).sqrt()
        require(
            distance.lo > 0
            and (not self.offset or ip(self.u, p).lo <= 0 <= ip(self.u, p).hi),
            "profile",
        )
        return distance, v, p, adj

    def evaluate(self, row):
        d, v, p, adj = self.projected(self.residual(row))
        return dict(
            distance=d.show(9),
            ceiling=power(d).show(9)[1],
            offset=adj.show(9),
            scale_all=price(d).show(8)[0],
        )
