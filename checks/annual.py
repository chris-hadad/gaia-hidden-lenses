"""Two possible lens masses and a continuous unresolved light and position record.

All examples are synthetic. Angles are in mas, time in Julian years, lengths
in au. Positive depth is away. Only the standard library is required.
"""

from dataclasses import dataclass
from math import cos, sin, sqrt, hypot, pi
from statistics import NormalDist

TAU = 2 * pi
K = 8.144
LIGHT = 499.004783836 / 31557600.0
E = 0.0167
Y = 0.5 * sqrt(1 - E * E)
Z = sqrt(3) * Y
S, L, M = 0.25, 0.75, 5.0


@dataclass(frozen=True)
class Orbit:
    mass: float
    source: float
    axis: float
    e: float
    depth: float
    companion: float
    speed: float
    both: bool


def orbit(mass=10.0, side=1, both=False):
    if not 4 <= mass <= 12 or side not in (-1, 1):
        raise ValueError("Use a mass from 4 to 12 and a depth sign of +1 or -1.")
    ps = L - (L - S) * M / mass
    a = (ps - S) / (ps + S if both else ps)
    k = TAU * LIGHT
    h = E - k * Z
    # The minor-axis length and the clock together give one quadratic.
    aa = 1 + (a * k) ** 2
    bb = a * a * h * k
    cc = -a * a * (1 - h * h - Y * Y)
    depth = (-bb + side * sqrt(bb * bb - aa * cc)) / aa
    e = h + k * depth
    if not 0 < e < 1 or abs((a * Y) ** 2 + depth**2 - a * a * (1 - e * e)) > 1e-12:
        raise ValueError("The minor axis is inconsistent with a Kepler orbit.")
    lo, hi = 0.0, 5.0
    for _ in range(70):
        q = (lo + hi) / 2
        if q**3 < abs(a) ** 3 * (1 + q) ** 2:
            lo = q
        else:
            hi = q
    speed = TAU * abs(depth) * 4.74047 / (1 - e * e)
    return Orbit(mass, ps, a, e, depth, hi if a else 0.0, speed, both)


def anomaly(mean, eccentricity):
    # The monotone Kepler equation is bracketed by mean +/- 1.
    lo, hi = mean - 1.0, mean + 1.0
    for _ in range(58):
        z = (lo + hi) / 2
        if z - eccentricity * sin(z) < mean:
            lo = z
        else:
            hi = z
    return (lo + hi) / 2


def images(source, lens, strength):
    dx, dy = (s - center for s, center in zip(source, lens))
    r = hypot(dx, dy)
    if r <= 0 or strength <= 0:
        raise ValueError("The ideal point-source calculation requires positive separation and strength.")
    # Compute the two roots and their absolute angular area magnifications.
    plus = (r + sqrt(r * r + 4 * strength)) / 2
    minus = -strength / plus
    a = 1 / (1 - (strength / plus**2) ** 2)
    b = 1 / ((strength / minus**2) ** 2 - 1)
    fraction = (a * plus + b * minus) / (r * (a + b))
    return a + b, lens[0] + fraction * dx, lens[1] + fraction * dy


def observe(t, o, baseline=0.0, moving=True):
    """Given observer time t, return flux, east and north for the two hypotheses.

    The other viewpoint is displaced east by baseline au. It has the same
    projected depth, so the barycentric arrival times still match.
    """
    phi = anomaly(TAU * t, E)
    ox, oy = cos(phi) - E + baseline, Y * sin(phi)
    tb = t + LIGHT * Z * sin(phi)
    lens = (14.0 * tb - 0.7 - L * ox, -2.4 - L * oy)
    original = (-S * ox, -S * oy)
    if moving:
        # Solve for the emission time explicitly, independently of the observer phase.
        tau = tb
        for _ in range(7):
            psi = anomaly(TAU * tau, o.e)
            tau = tb - LIGHT * o.depth * sin(psi)
        x = o.axis * (cos(psi) - o.e)
        y = o.axis * Y * sin(psi)
        if o.both:
            # Rotate by half a turn on the sky, preserving the depth of both components.
            original = (-S * (ox + x), -S * (oy + y))
        other = (o.source * (x - ox) + (o.source - S) * (o.e - E), o.source * (y - oy))
    else:
        other = (-o.source * ox, -o.source * oy)
    return images(original, lens, K * M * (L - S)), images(other, lens, K * o.mass * (L - o.source))


def velocity(t, o, moving=True):
    if not moving:
        return 0.0, 0.0
    phi = anomaly(TAU * t, E)
    tb = t + LIGHT * Z * sin(phi)
    psi = anomaly(TAU * tb, o.e - TAU * LIGHT * o.depth)
    speed = TAU * 4.74047 * o.depth * cos(psi) / (1 - o.e * cos(psi))
    return (speed if o.both else 0.0), speed


def differences(o, baseline=0.0, moving=True, count=400):
    for j in range(-count, count + 1):
        t = j / count
        a, b = observe(t, o, baseline, moving)
        yield t, 1e6 * (b[0] / a[0] - 1), 1000 * (b[1] - a[1]), 1000 * (b[2] - a[2])


def bound(light, position, low, high):
    """Information for two fixed Gaussian means. Inputs are squared distances."""
    if min(light, position) < 0 or not 0 < low < high or 3 * low >= 2 * high:
        raise ValueError("Need disjoint twenty-percent intervals and nonnegative information.")
    normal = NormalDist()
    d = sqrt(light + position)
    power = normal.cdf(d - normal.inv_cdf(0.95))
    target = normal.inv_cdf(0.95) + normal.inv_cdf(0.8)
    return d, power, normal.cdf(d / 2), sqrt(max(0.0, target**2 - d * d))


def audit():
    for mass in (4.0, 5.0, 6.0, 10.0, 12.0):
        o = orbit(mass)
        residual = max(max(map(abs, row[1:])) for row in differences(o, count=100))
        if residual > 2e-8:
            raise ValueError("The two model observations differ.")
        print(
            f"Lens {mass:g}   source parallax {o.source:.6f} mas   companion {o.companion:.6f} solar   K {o.speed:.4f} km/s"
        )
    o = orbit(both=True)
    if max(max(map(abs, row[1:])) for row in differences(o, count=100)) > 2e-8:
        raise ValueError("The rotated pair does not agree.")
    if any(a != b for a, b in (velocity(t / 100, o) for t in range(-100, 101))):
        raise ValueError("The radial velocities disagree.")
    print(f"Common radial velocity   companion {o.companion:.6f} solar   K {o.speed:.4f} km/s")
    print("Two image roots and both light-time corrections checked on the ideal track.")
    # Summary arithmetic only. These two numbers come from the separate observational study.
    d, p, accuracy, extra = bound(0.6627927011, 1.0057978319, 5.225710384, 8.0)
    if not (0.7408 < accuracy < 0.7409 and 0.3619 < p < 0.3621):
        raise ValueError("Conditional price drift.")
    print(
        f"Reported pair   D {d:.5f}   power {p:.5f}   accuracy ceiling {accuracy:.5f}   extra distance {extra:.5f}"
    )
    for shift in (0.01, 0.1, 1.0):
        vals = list(differences(orbit(), shift))
        light = max(abs(a) for t, a, x, y in vals)
        pos = max(hypot(x, y) for t, a, x, y in vals)
        print(
            f"East baseline {shift:g} au   largest sampled difference {light:.4f} ppm   {pos:.4f} microarcseconds"
        )


if __name__ == "__main__":
    audit()
