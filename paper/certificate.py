"""Exact propagation of the probability lower sums in the paper. No network or random draws."""

import sys
import numpy as np
from inputs import A, B, BOX, S, o, check, constants, dataset, shorter
from cells import lower, P, TOL
from finite_scores import correlate, VALUE

N = 220
GRID = np.arange(-N, N + 1, dtype=np.int64)
AHEAD = GRID[:, None] >= GRID[None, :]
ERROR = 40  # hundred-millionths per step
LIMITS = {
    "nominal": (979000, 981000, 80170000, 80204000),
    "dim": (1022000, 1030000, 79724000, 79731000),
    "early": (1012000, 1020000, 79845000, None),
    "missing": (1040000, 1050000, 76315000, None),
}


def terminal():
    """Floor of a lower endpoint for the normalized stopping loss."""
    # Taylor with positive terms and geometric remainder for exp(1/10).
    r = BOX(1)
    term = BOX(1)
    for j in range(1, 26):
        term = term / (10 * j)
        r += term
    exp = BOX(r.lo, (r + term / 100).hi)
    vals = [(exp**j if j >= 0 else 1 / exp ** (-j)).lo for j in range(-N, N + 1)]
    return np.array(
        [
            [min(VALUE, (21 * x + 19 * y) * VALUE // (344 * S)) for y in vals]
            for x in vals
        ],
        dtype=np.int64,
    )


def propagate(v, k):
    # Exact integer polynomial product with zero extension, followed by one floor.
    return correlate(v, k)


def four(laws):
    v = terminal()
    centers = []
    for depth in range(4):
        best = np.full_like(v, VALUE)
        for k in laws:
            np.minimum(best, propagate(v, k), out=best)
        v = best
        centers.append(int(v[N, N]))
    check(centers[-1] - 4 * ERROR >= 3562000, "four-night bound")
    return centers


def five(laws, first=A):
    """The state gives the two rounded log scores and how many A choices have been used."""
    end = np.where((GRID[:, None] >= 31) | (GRID[None, :] >= 26), VALUE, 0).astype(
        np.int64
    )
    v = [end] * 6
    for taken in range(4, 0, -1):
        w = [None]
        for i in range(1, taken + 1):
            left = propagate(v[i + 1], laws[first[i]])
            right = propagate(v[i], laws[B[taken - i]])
            w.append(np.where(AHEAD, left, right))
        v = w
    return int(propagate(v[1], laws[first[0]])[N, N])


def robustness():
    """Transfer both directions by bracketing the normal quantile."""

    def shift(p, step, upper):
        a, b = -5 * S, 5 * S
        for _ in range(60):
            t = (a + b) // 2
            q = o.cdf(BOX(t, t))
            if q.hi < p.lo:
                a = t
            elif q.lo > p.hi:
                b = t
            else:
                break
        check(b - a < S // 10**9, "quantile bracket")
        t = b if upper else a
        return o.cdf(BOX(t, t) + (step if upper else -step))

    delta = BOX(".006")

    def up(t):
        return shift(t, delta, True)

    size = up(BOX(".00981"))
    power = shift(BOX(".80170"), delta, False)
    extra = up(BOX(".01")) - BOX(".01")
    seven = up(BOX(".79025") + 10 * extra)
    four = up(BOX(".780") + BOX("8.6") * extra)
    check(
        size.hi < S // 100
        and power.lo > 8 * S // 10
        and max(seven.hi, four.hi) < 8 * S // 10,
        "neighborhood",
    )
    fixed = up(BOX(".00950"))
    fpower = shift(BOX(".82"), delta, False)
    bright = shift(BOX(".00989"), BOX(".004"), True)
    bpower = shift(BOX(".80140"), BOX(".004"), False)
    check(
        max(fixed.hi, bright.hi) < S // 100 and min(fpower.lo, bpower.lo) > 8 * S // 10,
        "uniform transfer",
    )
    return [size, power, seven, four, fixed, fpower, bright, bpower]


def verify():
    constants()
    check(VALUE == 10**8 and P == 10**12 and TOL <= 300000 and ERROR == 40, "scales")
    g, change, positions = dataset()
    short = shorter(g)
    mass = []

    def kernel(*a):
        z = lower(*a)
        mass.append(P - int(z.sum()))
        return z

    for key, val in short.items():
        print(key, float(val) if isinstance(val, BOX) else [float(x) for x in val])
    print("day 365", [[float(x) for x in pos] for pos in positions], flush=True)
    print("transfer", [float(x) for x in robustness()], flush=True)
    result = {name: [] for name in LIMITS}
    for state in range(3):
        nominal = {d: kernel(g[d], state) for d in A + B + (-44,)}
        for name in result:
            if name in change:
                laws = {
                    d: kernel(g[d], state, False, change[name][d][state]) for d in A + B
                }
            else:
                laws = nominal
            first = A[1:] + (-44,) if name == "missing" else A
            value = five(laws, first)
            result[name].append(value)
            print(name, state, value, flush=True)
    for name, (lo, hi, a, b) in LIMITS.items():
        x, y, z = result[name]
        e = 5 * ERROR
        check(lo < x - e and x + e < hi, "size " + name)
        if name == "nominal":
            check(y - e > a and z - e > b, "power")
        else:
            check(y + e < a and (b is None or z + e < b), "transfer " + name)
    levels = four([kernel(row, 0, True) for row in g.values()])
    print("floored four-night costs", levels)
    check(len(mass) == 127, "incomplete kernel check")
    print("kernels", len(mass), "largest deficit in trillionths", max(mass))
    print("PASS five versus eight and sensitivity controls")


if __name__ == "__main__":
    check(len(sys.argv) == 1, "no options")
    verify()
