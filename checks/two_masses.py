"""One circular source orbit in each model. An independent six-point Fourier construction."""

from math import cos, sin, pi, hypot, sqrt, fsum
from seasons import require, project, dot, LIMIT, N

TIMES = [(j - 2.5) / 2 for j in range(6)]
A = 8.144 * 0.8 * 30
TAU = 2 * pi


def periodic(t, period):
    return cos(TAU * t / period), sin(TAU * t / period)


def plane(t):
    return 180 * t - 30 * cos(TAU * (t - TIMES[0])), 160.0


def add(*terms):
    return tuple(map(fsum, zip(*terms, strict=True)))


def scaled(a, v):
    return tuple(a * x for x in v)


def shift(d, strength):
    r = hypot(*d)
    return scaled(2 * strength / (r * (r + hypot(r, 2 * sqrt(strength)))), d)


def orbit(coefficients, t, period):
    return tuple(dot(periodic(t, period), pair) for pair in zip(*coefficients))


def decompose(v):
    """Exact in real arithmetic on the six half years, with v in chronological order."""
    mean = scaled(1 / 6, add(*v))
    slope = scaled(-2 / 3, add(*(scaled((-1) ** i, row) for i, row in enumerate(v))))
    remain = [
        add(row, scaled(-t, slope), scaled(-1, mean)) for t, row in zip(TIMES, v, strict=True)
    ]

    def harmonic(period):
        return [
            scaled(
                1 / 3,
                add(
                    *(
                        scaled(periodic(t, period)[k], row)
                        for t, row in zip(TIMES, remain, strict=True)
                    )
                ),
            )
            for k in range(2)
        ]

    return mean, slope, harmonic(3.0), harmonic(1.5)


def construct(ratio=0.5):
    require(0.5 <= ratio <= 1.0, "Ratio outside the proof")
    u = [(0.0, 0.0)] * 6
    for _ in range(16):
        values = [scaled(1 - ratio, shift(add(plane(t), h), A)) for t, h in zip(TIMES, u)]
        mean, slope, V, H = decompose(values)
        u = [scaled(-1, orbit(H, t, 1.5)) for t in TIMES]
    return mean, slope, V, [scaled(-1, row) for row in H]


def observe(t, model, ratio=0.5):
    mean, slope, V, U = model
    d = plane(t)
    heavy = add(d, orbit(U, t, 1.5))
    light = add(d, mean, scaled(t, slope), orbit(V, t, 3.0))
    return heavy, light, add(heavy, shift(heavy, A)), add(light, shift(light, ratio * A))


def radius(H):
    (a, b), (c, d) = H
    return (hypot(a + d, b - c) + hypot(a - d, b + c)) / 2


def companion(rad, T):
    lo, hi = 0.0, 1.0

    def size(q):
        return 5 * q * (T / (1 + q)) ** (2 / 3)

    require(0 <= rad <= size(hi), "Kepler limit")
    for _ in range(60):
        mid = (lo + hi) / 2
        if size(mid) < rad:
            lo = mid
        else:
            hi = mid
    require(abs(size(hi) - rad) < 1.0e-10, "Kepler reconstruction")
    return hi


def contrast(model):
    X, s, z = [], [], []
    for j, t in enumerate(TIMES):
        X.extend([[1, 0, t, 0, (-1) ** j], [0, 1, 0, t, 0]])
        d = plane(t)
        s.extend(shift(d, A))
        z.extend(add(observe(t, model)[2], scaled(-1, d)))
    w = project(X, s)
    return hypot(*w), dot(w, z) / hypot(*w)


def flux_range(model):
    values = []
    for t in TIMES:
        y = observe(t, model)[2]
        z = (A / hypot(*y) ** 2) ** 2
        values.append((1 - 0.25 * z) / (1 - z))
    span = sqrt(max(values) / min(values))
    return (span - 1) / (span + 1)


def audit():
    model = construct()
    high, low = [], []
    for t in TIMES:
        x, y, u, v = observe(t, model)
        require(hypot(*x) > 150 and hypot(*y) > 150, "Resolution")
        require(hypot(*add(u, scaled(-1, v))) < 1.0e-10, "Mismatch at a booked time")
        for area, d, image in [(A, x, u), (A / 2, y, v)]:
            q = area / hypot(*image) ** 2
            require(q < 1 and hypot(*add(d, scaled(q - 1, image))) < 1.0e-10, "Lens equation")
        high.append(hypot(*u))
        low.append(hypot(*v))
    a, b = contrast(model)
    require(abs(a - 0.873153957) < 1.0e-7 and abs(b - 0.706847391) < 1.0e-7, "Fixed signed test")
    for T, H in zip((3.0, 1.5), model[2:], strict=True):
        r = radius(H)
        q = companion(r, T)
        print(f"{T:g} yr   angular radius {r:.6f} mas   companion {q:.6f} solar masses")
    print(
        f"Six identical positions   lens masses 0.80 and 0.40   worst difference {max(abs(x - y) for x, y in zip(high, low)):.2g} mas"
    )
    print(
        f"Common signal against ordinary motion   {b:.6f} mas   power {N.cdf(b / 0.20 - LIMIT):.6f}"
    )
    print(f"Half-range sufficient on each light curve   {1.0e6 * flux_range(model):.4f} ppm")
    for j in range(6):
        _, _, u, v = observe(TIMES[j] + 60 / 365.25, model)
        print(f"Move visit {j + 1} by 60 days   separation {hypot(*add(u, scaled(-1, v))):.6f} mas")


if __name__ == "__main__":
    audit()
