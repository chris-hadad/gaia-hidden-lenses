"""Five readings with arbitrary nightly increases. A lower bound on success in three coordinate systems."""

from math import factorial
import numpy as np
from inputs import A, B, BOX, S, check, dataset, constants
from cells import P, lower
from finite_scores import correlate, VALUE

N = 110
WIDTH = 2 * N + 1
DATES = A + B
SCALE = 10**8
ORDER = 20


def legendre(n, x):
    old, now = 1, x
    for j in range(2, n + 1):
        old, now = now, ((2 * j - 1) * x * now - (j - 1) * old) / j
    return now


def sign(t):
    """Sign of P_n(t/S) by scaled integer evaluation."""
    p, q = 1, t
    for j in range(2, ORDER + 1):
        p, q = q, (2 * j - 1) * t * q - (j - 1) ** 2 * S * S * p
    return 1 if q > 0 else -1 if q < 0 else 0


def rule():
    n = ORDER
    # Bound on the integrated Gaussian derivative, using the Gauss remainder.
    check(
        9 ** (4 * n) * factorial(n) ** 8 * 10**18
        < (2 * n + 1) ** 2 * factorial(2 * n) ** 5,
        "dither remainder",
    )
    nodes = []
    stop = -S
    for guess in np.polynomial.legendre.leggauss(n)[0]:
        a, b = int(guess * S) - 10**28, int(guess * S) + 10**28
        check(stop < a < b < S and sign(a) * sign(b) == -1, "Gauss brackets")
        while b - a > 1:
            mid = (a + b) // 2
            side = sign(mid)
            check(side != 0, "interior root")
            if side == sign(a):
                a = mid
            else:
                b = mid
        stop = b
        t = BOX(a, b)
        weight = (1 - t * t) / (n * n * legendre(n - 1, t) ** 2)
        w = weight.lo * SCALE // S
        check(0 < w and w * 10 < SCALE, "weight")
        nodes.append((t / 20, w))
    check(
        len(nodes) == n and SCALE - n <= sum(w for t, w in nodes) <= SCALE, "quadrature"
    )
    return nodes


def rotate(x, y, state):
    if state == 0:
        return -x, -y
    if state == 1:
        return x, x - y
    if state == 2:
        return y, y - x
    raise ValueError("unknown truth")


def integrate(gram, state, nodes):
    """Averaged subprobability on the two favorable score coordinates."""
    p = np.zeros((361, 361), dtype=np.int64)
    for shift, w in nodes:
        k = lower(gram, state, False, (shift, shift))
        check(int(k.max()) * w < 2**63, "mixture range")
        p += (k * w) // SCALE
    x, y = np.nonzero(p)
    u, v = rotate(x - 180, y - 180, state)
    used = (abs(u) <= 180) & (abs(v) <= 180)
    out = np.zeros_like(p)
    out[180 + u[used], 180 + v[used]] = p[x[used], y[used]]
    check(P - 5 * 10**6 <= int(out.sum()) <= P, "mixture deficit")
    return out


def minorant(v):
    """Largest coordinatewise increasing minorant on the finite square."""
    return np.minimum.accumulate(np.minimum.accumulate(v[::-1, ::-1], axis=0), axis=1)[
        ::-1, ::-1
    ]


def step(z, kernel):
    # Below the square success is credited zero. Above it clamp each coordinate.
    i, j = np.nonzero(kernel)
    px = max(0, int(i.max()) - 180)
    py = max(0, int(j.max()) - 180)
    extended = np.pad(z, ((0, px), (0, py)), mode="edge")
    return correlate(extended, kernel)[:WIDTH, :WIDTH]


def choose(left, right, state):
    g = np.arange(-N, N + 1, dtype=np.int64)
    x, y = g[:, None], g[None, :]
    # At a clipped coordinate, include every choice still possible.
    diff = (y - x, y, -y)[state]
    z = np.where(diff >= 2, left, right)
    if state == 0:
        z = np.where((y == N) & (diff < 2), np.minimum(left, right), z)
    return minorant(z)


def bound(laws, state):
    g = np.arange(-N, N + 1, dtype=np.int64)
    x, y = g[:, None], g[None, :]
    win = [(-x < 29) & (-y < 27), x >= 29, x >= 27][state]
    v = [np.broadcast_to(win, (WIDTH, WIDTH)).astype(np.int64) * VALUE] * 6
    for taken in range(4, 0, -1):
        w = [None]
        for i in range(1, taken + 1):
            left = step(v[i + 1], laws[A[i]])
            right = step(v[i], laws[B[taken - i]])
            w.append(choose(left, right, state))
        v = w
    return int(step(v[1], laws[A[0]])[N, N])


def verify():
    constants()
    gram, _, _ = dataset()
    nodes = rule()
    values = []
    for state in range(3):
        laws = {d: integrate(gram[d], state, nodes) for d in DATES}
        worst = max(P - int(k.sum()) for k in laws.values())
        v = bound(laws, state)
        # Both quadrature errors together are below one unit per transition.
        check(v - 5 > (99011000, 80313000, 80140000)[state], "uniform power or size")
        print(
            "truth",
            state,
            "deficit in trillionths",
            worst,
            "success units",
            v,
            flush=True,
        )
        values.append(v)
    print("PASS uniform brightness-floor certificate")
    return values


if __name__ == "__main__":
    verify()
