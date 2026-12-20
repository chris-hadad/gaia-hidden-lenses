"""A standalone stress test with paired circular orbits and two hidden amplitudes."""

from math import cos, sin, sqrt, pi, log1p
from random import Random


def null_means():
    # Integrate over the phase perpendicular to separation, then its inclination.
    n = 128
    a, b = 0.0, 0.0
    for i in range(n):
        t = 2 * pi * i / n
        line = 2.5 * cos(t) / sqrt(2) * sqrt(0.75)
        a += sin(line) / line if line else 1.0
        b += cos(2.5 * sin(t) / sqrt(2))
    return a / n, b / n


def check(n=120000):
    a, b = null_means()
    rng = Random(512009)
    totals = [[0.0] * 7 for _ in range(4)]
    for _ in range(n):
        z = rng.uniform(-sqrt(0.75), sqrt(0.75))
        x = 2 * sqrt(1 - z * z)
        t = rng.uniform(-pi, pi)
        vr, vt = z * cos(t) / sqrt(2), sin(t) / sqrt(2)
        u = rng.uniform(-pi, pi)
        r = sqrt(1 - rng.uniform(-1, 1) ** 2) if rng.random() < 0.2 else 0.0
        ex, ey = rng.gauss(0, 0.04), rng.gauss(0, 0.04)
        y = sqrt(x * x - 1)
        w = sqrt(max(0, x * x - 2.25))
        f = 16 * (y - w) / (5 * pi * x * x)
        h = 16 * (y - 1.5 * w) / (5 * pi * x**4)
        for j, d in enumerate((1.0, 1.15)):
            for index, amp in enumerate((0.6632653670330764, 2.2649094397538247)):
                row = totals[2 * j + index]
                along = d * vr + amp * r * cos(u) + ex
                across = d * vt + amp * r * sin(u) + ey
                keep = x * (along**2 + across**2) <= 6.25
                Z = b * cos(2.5 * along) - a * cos(2.5 * across)
                diff = across**2 - along**2
                score = 2 * f * (diff if keep else -8 / x) - h
                raw = 2 * f * diff - h
                row[0] += keep
                row[1] += Z
                row[2] += Z * Z
                row[3] += Z * keep
                row[4] += raw
                row[5] += score
                row[6] += log1p(0.14 * (score - 1e-12))
    return [
        dict(
            n=n,
            reported=int(k),
            cosine=c / n,
            cosine_se=sqrt((q - c * c / n) / (n - 1) / n),
            survivors=s / k,
            raw=u / n,
            window=m / n,
            log_growth=g / n,
        )
        for k, c, q, s, u, m, g in totals
    ]
