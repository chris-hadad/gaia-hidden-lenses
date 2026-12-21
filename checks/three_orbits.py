"""Three artificial orbits and a 43-night observing experiment. Standard library only."""

from math import acos, atan2, cos, degrees, erf, floor, fsum, pi, radians, sin, sqrt

K = 0.01720209895
LIGHT_SPEED = 299792.458 * 86400 / 149597870.7
RAD = radians(1 / 3600)
WIDTH = 2 / sqrt(8 * 0.6931471805599453)
# Tangent offsets, nominal rates, geocentric range and scaled radial speed.
STATES = (
    (4.409999999999869, -3.779999999999994, -74.508, 1.701, 39.25, 0.14),
    (
        4.421798570624447,
        -3.7893742597500015,
        -74.50570951820632,
        1.7051262006384442,
        39.23921971992755,
        0.059668812089352555,
    ),
    (
        5.71480678786404,
        -3.7669114125791454,
        -74.50686027412317,
        1.7045798698640848,
        39.244052196698824,
        0.03678471711721598,
    ),
)
DAYS = (
    -56,
    -54,
    -52,
    -48,
    -46,
    -44,
    -42,
    -38,
    -36,
    -34,
    -32,
    -28,
    -26,
    -24,
    -22,
    -18,
    -6,
    -4,
    -2,
    2,
    4,
    6,
    8,
    12,
    14,
    16,
    18,
    22,
    24,
    26,
    28,
    32,
    34,
    36,
    38,
    42,
    44,
    46,
    48,
    52,
    54,
    56,
    58,
)


def check(test, label):
    if not test:
        raise ValueError(label)


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b))


def combine(a, b, u=1.0, v=1.0):
    return tuple(u * x + v * y for x, y in zip(a, b))


def norm(x):
    return sqrt(dot(x, x))


def unit(x):
    s = norm(x)
    return tuple(a / s for a in x)


def cross(x, y):
    a, b, c = x
    u, v, w = y
    return b * w - c * v, c * u - a * w, a * v - b * u


def frame(lon, lat):
    a, b = radians(lon), radians(lat)
    east = (-sin(a), cos(a), 0.0)
    aim = (cos(b) * cos(a), cos(b) * sin(a), sin(b))
    return aim, east, cross(aim, east)


class Orbit:
    """Recover orbital axes and solve Kepler's equation at emission."""

    def __init__(self, p, lon=8.0, lat=5.0):
        x, y, u, w, rho, vr = p
        aim, east, north = self.triad = frame(lon, lat)
        sight = combine(aim, combine(east, north, x, y), v=RAD)
        n = unit(sight)
        r = combine((1, 0, 0), n, v=rho)
        v = combine((0, K, 0), combine(east, north, u, w), v=RAD * rho / norm(sight))
        v = combine(v, n, v=vr * K / sqrt(norm(r)) - dot(v, n))
        self.initial = r, v
        self.range = rho
        momentum = cross(r, v)
        self.a = 1 / (2 / norm(r) - dot(v, v) / K**2)
        evec = combine(cross(v, momentum), unit(r), 1 / K**2, -1.0)
        self.e = norm(evec)
        self.inc = degrees(acos(unit(momentum)[2]))
        check(self.a > 0 and 1e-8 < self.e < 1, "elliptic example required")
        self.p = unit(evec)
        self.q = cross(unit(momentum), self.p)
        self.b = self.a * sqrt(1 - self.e**2)
        e0 = atan2(dot(r, self.q) / self.b, dot(r, self.p) / self.a + self.e)
        self.mean = e0 - self.e * sin(e0)

    def location(self, dt):
        mean = self.mean + dt * K / self.a**1.5
        low, high = mean - self.e, mean + self.e
        for _ in range(54):
            e = (low + high) / 2
            if e - self.e * sin(e) < mean:
                low = e
            else:
                high = e
        return combine(self.p, self.q, self.a * (cos(e) - self.e), self.b * sin(e))

    def direction(self, t):
        eye = observer(t)
        dt = t
        for _ in range(6):
            delta = combine(self.location(dt), eye, v=-1)
            correction = (self.range - norm(delta)) / LIGHT_SPEED
            if abs(t + correction - dt) < 1e-12:
                return unit(delta)
            dt = t + correction
        raise ArithmeticError("light time")

    def position(self, t):
        direction = self.direction(t)
        u, x, y = (dot(direction, axis) for axis in self.triad)
        check(u > 0, "projection")
        return x / (u * RAD), y / (u * RAD)


def observer(t):
    """Geocenter plus a rotating station. Day zero is local midnight."""
    earth = cos(K * t), sin(K * t), 0.0
    b, i, phi = radians(33), radians(23.44), K * t + 2 * pi * t
    p, q, h = cos(b) * cos(phi), cos(b) * sin(phi), sin(b)
    ground = (p, q * cos(i) + h * sin(i), h * cos(i) - q * sin(i))
    return combine(earth, ground, v=6371.0 / 149597870.7)


def line(center, base, width=WIDTH):
    den = width * sqrt(2)
    edges = [erf((base + j - 6.5 - center) / den) for j in range(14)]
    return [(b - a) / 2 for a, b in zip(edges, edges[1:])]


def stamp(track, nodes=3, width=WIDTH):
    """Unscaled pixel fractions for a short exposure, in the common tangent frame."""
    m, n = (floor(fsum(x) / nodes + 0.5) for x in zip(*track))
    out = {}
    for x, y in track:
        a, b = line(x, m, width), line(y, n, width)
        for j, uy in enumerate(b, n - 6):
            for i, ux in enumerate(a, m - 6):
                out[i, j] = out.get((i, j), 0.0) + ux * uy / nodes
    return out


def photo(body, day, nodes=3):
    return stamp(
        [
            body.position(day + 30 / 86400 * ((i + 0.5) / nodes - 0.5))
            for i in range(nodes)
        ],
        nodes,
    )


def photon_count():
    return 5 * 10 ** (-0.4) / dot(line(0, 0), line(0, 0))


def measurements(states=STATES, dates=DAYS, nodes=3):
    bodies = [Orbit(p) for p in states]
    rows = []
    for day in dates:
        frames = [photo(body, day, nodes) for body in bodies]
        all_keys = sorted(set().union(*frames))
        diffs = [
            [
                photon_count() * (image.get(k, 0.0) - frames[0].get(k, 0.0))
                for k in all_keys
            ]
            for image in frames[1:]
        ]
        a, b = diffs
        rows.append((dot(a, a), dot(b, b), dot(a, b)))
    return rows
