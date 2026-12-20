"""Orbit and position models. Positions in AU, time in years, velocity in km/s."""

from math import pi, log
import numpy as np

U = 4.74047
V = 2 * pi * U
A, B = 3800, 125000
LO, HI = 8000, 12000
D = 5.5
SIG = 0.045
E_CUT = np.array([0, 0.45, 0.70, 0.82, 0.9])
E_MAX = 0.9
J = np.array([0.0, 0.08, 0.14, 0.20, 0.26, 0.32, 0.38, 0.44, 0.50])
K = 21
GAP = log(B / A) / 20
EDGE = 0.0011
MARGIN = 1.38
WIDTH = log((HI + MARGIN) / (LO - MARGIN))
CFG = {"P_year": [40.0, 80.0], "centre_error_AU": 0.02, "host_solar": 0.6}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def radius(p, j):
    return j * D / (2 * U * np.sin(pi * D / p))


def kappa(q):
    return q / (1 + q) - q**4 / (1 + q**4)


def ratio(p, j):
    target = radius(p, j) / np.cbrt(CFG["host_solar"] * p**2)
    lo = np.zeros_like(target)
    hi = lo + 0.45
    require(np.all((target >= 0) & (target <= kappa(hi))), "unavailable chord")
    for _ in range(54):
        v = (lo + hi) / 2
        mask = kappa(v) < target
        lo = np.where(mask, v, lo)
        hi = np.where(mask, hi, v)
    return np.where(j > 0, (lo + hi) / 2, 0.0)


def knot(e):
    return K * np.searchsorted(E_CUT[1:-1], e, side="right")


def orbit_marks(rng, n, paired=False):
    """Proposal in eccentric anomaly. Multiply by x to sample uniform time."""
    t = n // 2 if paired else n
    e = E_MAX * np.sqrt(rng.random(t))
    E = rng.uniform(0, 2 * pi, t)
    b, c = e * np.cos(E), e * np.sin(E)
    if paired:
        require(n == 2 * t, "partner count")
        b, c, e = np.r_[b, -b], np.r_[c, -c], np.tile(e, 2)
    x = 1 - b
    z = rng.random(n)
    s = np.sqrt(1 - z**2)
    phi = rng.uniform(0, 2 * pi, n)
    # z is the absolute inclination cosine of the separation to the sight line.
    a_factor = s * x
    m = np.sqrt(s / x) * (
        s * c + np.sqrt(1 - e**2) * (z * np.cos(phi) + 1j * np.sin(phi))
    )
    return x, a_factor, m, knot(e)


def inner_marks(rng, n):
    """Circular orbits expressed in the true instantaneous separation frame."""
    p = rng.uniform(*CFG["P_year"], n)
    u = rng.uniform(-1, 1, n)
    rot = np.exp(1j * rng.uniform(0, 2 * pi, n))
    psi = rng.uniform(0, 2 * pi, n)
    pos = rot * np.sqrt(1 - u * u) * radius(p, 1.0)
    vel = rot * (u * np.cos(psi) + 1j * np.sin(psi))
    centre = (
        CFG["centre_error_AU"]
        * np.sqrt(rng.random(n))
        * np.exp(1j * rng.uniform(0, 2 * pi, n))
    )
    return pos, vel, centre


def shifted(r, delta):
    """Positive preimage for the measured radius r, Jacobian and derotation."""
    proj = np.sqrt(r * r - delta.imag**2)
    t = proj - delta.real
    w = r * r / (proj * t)
    rot = (proj - 1j * delta.imag) / r
    return t, w, rot


def sample(rng, n, r):
    x, h, m, block = orbit_marks(rng, n, True)
    pos, vel, centre = inner_marks(rng, n)
    y = np.log(r / (A * h)) / GAP
    aux = rng.uniform(-EDGE, 1 + EDGE, n)
    layer = block + np.clip(np.floor(y + aux).astype(int), 0, K - 1)
    return x, h, m, pos, vel, centre, aux, layer, rng.random(n)


def conditional(marks, r, dil, cdf):
    x, h, m, pos, vel, centre, aux, layer, u = marks
    # Same random mark for paired comparisons, a fresh draw per proposed system.
    j = J[np.sum(cdf[layer, :-1] < u[:, None], axis=1)]
    t, w, rot = shifted(r, centre + j * pos)
    gap = np.log(t / r) / GAP
    require(np.max(abs(gap)) < EDGE, "support")
    keep = (t <= B * h) & (t >= A * h) & (aux >= gap) & (aux < 1 + gap)
    weights = x * w * (1 + 2 * EDGE) * keep / len(m)
    require(weights.sum() < 1.003, "total weight")
    # Exact first inner chord. Outer chord controlled by the finite-time bound.
    means = (dil * V * m / np.sqrt(t) + j * vel) * rot
    return means, weights, j


def subdivide(values):
    return np.sort(np.r_[values, (values[1:] + values[:-1]) / 2])


def times(rng, n):
    """iid times via acceptance from uniform E at each independently fixed e."""
    e = 0.9 * np.sqrt(rng.random(n))
    E = np.empty(n)
    todo = np.arange(n)
    while len(todo):
        value = rng.random(len(todo)) * 2 * pi
        E[todo] = value
        todo = todo[1.9 * rng.random(len(todo)) > 1 - e[todo] * np.cos(value)]
    return e, E


def plane(rng, n):
    p = rng.normal(size=(n, 3))
    p /= np.linalg.norm(p, axis=1)[:, None]
    q = np.cross(p, rng.normal(size=(n, 3)))
    q /= np.linalg.norm(q, axis=1)[:, None]
    return p, q


def sky(p):
    return p[:, 0] + 1j * p[:, 1]


def eccentric(mean, e):
    mean = (mean + pi) % (2 * pi) - pi
    a = mean + 0.85 * e * np.sign(mean)
    for _ in range(10):
        a -= (a - e * np.sin(a) - mean) / (1 - e * np.cos(a))
    require(np.max(abs(a - e * np.sin(a) - mean)) < 1e-13, "mean anomaly")
    return a
