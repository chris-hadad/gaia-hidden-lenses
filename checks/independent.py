"""Second construction using the scale factor and composite Simpson integration.

This is a numerical check. The existence and smoothness arguments are in MATCH.md.
"""

from math import exp, sqrt
from functools import lru_cache

C = 299792.458 / 70 / 147
T = 0.295
X = 0.510
NODES = (X, 0.706, 0.934, 1.321, 1.484, 2.33)
EPS = 1e-7


def q(z):
    a = 1 / (1 + z)
    return 0.69991 * a**2.7 * exp(3.6 * (1 - a))


def h(z, m, residual):
    x = 1 + z
    return 1 / sqrt((m + 0.00009 * x) * x**3 + residual(z))


def integrate(lo, hi, m, residual, panels=240):
    """Under a=1/(1+z), the Jacobian cancels a squared in the height."""
    if lo == hi:
        return 0.0
    a, b = 1 / (1 + hi), 1 / (1 + lo)
    step = (b - a) / (2 * panels)

    def f(v):
        return 1 / sqrt(m * v + 0.00009 + v**4 * residual(1 / v - 1))

    return (
        step
        / 3
        * (
            f(a)
            + f(b)
            + sum(
                (2 if j % 2 == 0 else 4) * f(a + j * step) for j in range(1, 2 * panels)
            )
        )
    )


def solve(fn, a, b):
    if not fn(a) > 0 > fn(b):
        raise ValueError("missing sign change")
    for _ in range(55):
        v = (a + b) / 2
        if fn(v) > 0:
            a = v
        else:
            b = v
    return (a + b) / 2


def step(v):
    if v <= 0:
        return 0.0
    if v >= 1:
        return 1.0
    return 1 / (1 + exp(max(-700, min(700, 1 / v - 1 / (1 - v)))))


def tail(z):
    return q(z) - 0.009 * (1 + z) ** 3


def profile(u, v):
    def result(z):
        if z <= T:
            return u
        if z < T + EPS:
            return u + (v - u) * step((z - T) / EPS)
        if z < X - EPS:
            return v
        if z < X:
            return v + (tail(z) - v) * step((z - X + EPS) / EPS)
        return tail(z)

    return result


def distance(z, rival):
    cuts = [0, T, T + EPS, X - EPS, X, z]
    sites = sorted({v for v in cuts if v <= z})
    return sum(integrate(a, b, 0.309, rival) for a, b in zip(sites, sites[1:]))


@lru_cache(maxsize=1)
def match():
    target = integrate(0, T, 0.30, q) ** 2 * h(T, 0.30, q)

    def low(u):
        def const(z):
            return u

        return integrate(0, T, 0.309, const) ** 2 * h(T, 0.309, const) - target

    u = solve(low, 0.70, 0.80)
    first = integrate(0, X, 0.30, q)
    v = solve(lambda y: distance(X, profile(u, y)) - first, 0.74513, 0.74518)
    if not u > v > tail(X - EPS) > tail(2.33) > 0:
        raise ValueError("order")
    return u, v


def compare(z, gentle=False):
    if gentle:
        join = solve(lambda x: q(x) - 0.7672, 0.51, 0.70)

        def rival(x):
            return 0.7672 if x < join else q(x)

        mr = integrate(0, min(z, join), 0.30, rival)
        if z > join:
            mr += integrate(join, z, 0.30, rival)
        hr = h(z, 0.30, rival)
    else:
        rival = profile(*match())
        mr = distance(z, rival)
        hr = h(z, 0.309, rival)
    ht = h(z, 0.30, q)
    mt = integrate(0, z, 0.30, q)
    return {
        "z": z,
        "q_target": q(z),
        "q_rival": rival(z),
        "radial": [C * ht, C * hr],
        "transverse": [C * mt, C * mr],
        "volume": [
            C * (z * mt * mt * ht) ** (1 / 3),
            C * (z * mr * mr * hr) ** (1 / 3),
        ],
    }


def check():
    rows = [compare(z) for z in (T, *NODES)]
    differences = [
        abs(a - b)
        for row in rows
        for name in (("volume",) if row["z"] == T else ("radial", "transverse"))
        for a, b in [row[name]]
    ]
    if len(differences) != 13 or max(differences) > 2e-9:
        raise ValueError("second integration")
    return dict(
        before=match()[0],
        after=match()[1],
        max_error=max(differences),
        pairs=rows,
        gentle=[compare(z, gentle=True) for z in (T, *NODES)],
    )


if __name__ == "__main__":
    import json

    print(json.dumps(check(), indent=2))
