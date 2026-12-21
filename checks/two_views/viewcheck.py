"""Check the actual image pairs, covariance, schedules and individual satellite bounds."""

import hashlib
import json
from math import cos, sin, exp, hypot, sqrt, pi, radians, fsum
from pathlib import Path
from statistics import NormalDist

BOOK = Path(__file__).with_name("examples.json")
PIN = "d7303558494cbf45ba3241449161b713570eb7d23aa226f6b9f5ae975f80f0fc"
YEAR = 365.25
DELAY = 499.004783836 / 86400
RISK = 0.01 / 3000
GRID = {
    "k2": (372.5, -52.7, 1740.0, 0.20, 0.02, 2.0),
    "spitzer": (373.0, -94.4, 180.0, 0.05, 0.02, 2.0),
    "earth": (YEAR, 0.0, 110.0, 0.018, 0.004, 3.0),
    "scan": (YEAR, 0.0, 44.0, 0.32, 0.12, 10.0),
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def evidence(path=BOOK):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == PIN, "example file has changed")
    return json.loads(raw)


def epochs(k):
    if k == "scan":
        return [
            (j, year * YEAR + day + offset, 0)
            for j, (year, day, offset) in enumerate(
                (year, day, offset)
                for year in (-1, 0, 1, 2)
                for day in (-124, -95, -66, -39, 38, 55, 86, 108)
                for offset in (0.0, 0.074)
            )
            if j % 11 != 4
        ]
    if k == "earth":
        return [
            (j, (j // 221 - 1) * YEAR + (j % 221 - 110), j // 221)
            for j in range(884)
            if j % 9 < 6 and j % 37 != 4
        ]
    if k == "spitzer":
        return [(j, j - 1.0, 0) for j in range(31) if j % 11 != 3]
    require(k == "k2", "unknown receiver")
    times = [
        a + (b - a) * i / (n - 1)
        for a, b, n in [(-59.40, -33.06, 1290), (-29.18, 11.94, 2022)]
        for i in range(n)
    ]
    return [
        (j, t, int(t > -31) + int(t > 0.0))
        for j, t in enumerate(times)
        if j % 13 != 3 and j % 41 != 2 and abs(t + 27.0) > 0.5
    ]


def correction(cal, bank, k, row):
    j, t, segment = row
    if k == "scan":
        angle = 2.39996323 * (j // 2) + 0.012 * (j % 2)
        return (cal[0] + cal[2] * t / YEAR) * cos(angle) + (
            cal[1] + cal[3] * t / YEAR
        ) * sin(angle)
    center, duration = bank[segment]
    step = 9 if k == "k2" else 2
    c = cal[segment * step : (segment + 1) * step]
    value = c[0] + c[1] * (t - center) / duration
    if k == "k2":
        phase = 2 * pi * (t * 24 / 6.5 + 0.025 * sin(t)) * (-1 if segment == 2 else 1)
        for m in (1, 2, 3):
            value += c[2 * m] * sin(m * phase) + c[2 * m + 1] * cos(m * phase)
        value += c[8] * cos(2 * pi * t / 16.7 + 0.7)
    return value


def receiver(t, k):
    period, lag = GRID[k][:2]
    size = (period / YEAR) ** (2 / 3) * (1.01 if k == "scan" else 1.0)
    start = radians(90 + lag) + 2 * pi * (t - 93.6) / period
    phi = start
    for _ in range(7):
        phi = start - 2 * pi / period * DELAY * size * cos(radians(5)) * cos(phi)
    return size * complex(sin(phi), sin(radians(5)) * cos(phi))


def source(t, orbit):
    a, b = orbit["first"], orbit["second"]
    n = 2 * pi / orbit["period"]
    e = orbit["ecc"]
    m = n * t + orbit["phase"] + orbit["delta"]
    phase = m
    for _ in range(12):
        c, s = cos(phase), sin(phase)
        along = a[2] * c + b[2] * s
        deriv = b[2] * c - a[2] * s
        step = (phase - e * s + n * DELAY * along - m) / (1 - e * c + n * DELAY * deriv)
        phase -= step
        if abs(step) < 1.0e-13:
            break
    require(abs(step) < 1.0e-10, "emission phase")
    c, s = cos(phase), sin(phase)
    vel = n * (b[2] * c - a[2] * s) / (1 - e * c) * 149597870.7 / 86400.0
    return complex(*a[:2]) * c + complex(*b[:2]) * s, vel


def image(t, k, star):
    pos = receiver(t, k)
    theta = star["theta"]
    lens_parallax = star["lens"]
    p = lens_parallax - star["q"] * theta
    u = complex(*star["affine"]) + t * complex(*star["velocity"])
    lens = -theta * u - lens_parallax * pos
    src = p * (source(t, star["orbit"])[0] - pos)
    diff = src - lens
    d = abs(diff)
    require(d > 0, "zero separation")
    plus = (d + hypot(d, 2 * theta)) / 2
    minus = -(theta**2) / plus
    bright = 1 / abs(1 - (theta / plus) ** 4)
    faint = 1 / abs(1 - (theta / minus) ** 4)
    flux = bright + faint
    centre = lens + (bright * plus + faint * minus) * diff / (flux * d)
    return flux, centre, pos


def report(k, row, star):
    j, t, _ = row
    off = GRID[k][2] / 172800.0 * sqrt(0.6)
    mag = coord = 0.0
    for dt, weight in [(-off, 5 / 18), (0.0, 4 / 9), (off, 5 / 18)]:
        a, c, r = image(t + dt, k, star)
        if k == "scan":
            x, y, v, w, p, g = star["blend"]
            b = complex(x, y) + (t + dt) * complex(v, w) / YEAR - p * r
            angle = 2.39996323 * (j // 2) + 0.012 * (j % 2)
            coord += (
                weight
                * ((a * c + g * b) / (a + g) * complex(cos(angle), -sin(angle))).real
            )
            a += g
        mag += weight * a
    return (coord, mag) if k == "scan" else (mag - 1.0, 0.0)


def distance(times, delta, noise):
    # The correlated term is a latent scalar process. Filter its conditional mean and variance.
    white, red, tau = noise
    est = 0.0
    variance = red**2
    total = 0.0
    for j, (t, d) in enumerate(zip(times, delta, strict=True)):
        if j:
            require(t > times[j - 1], "unordered clocks")
            factor = exp(-(t - times[j - 1]) / tau)
            est *= factor
            variance = variance * factor**2 + red**2 * (1.0 - factor**2)
        z = d - est
        both = variance + white**2
        total += z * z / both
        est += variance * z / both
        variance *= white**2 / both
    return sqrt(total)


def schedule(k):
    rows = epochs(k)
    bank = {}
    for label in set(row[2] for row in rows):
        grid = [t for j, t, n in rows if n == label]
        bank[label] = (fsum(grid) / len(grid), max(grid) - min(grid))
    return rows, bank


def curve(pair, k, *, calibrated=False):
    spec = pair["response"][k]
    rows, bank = schedule(k)
    offset = pair.get("offsets", [0.0] * len(rows))
    require(len(offset) == len(rows) and max(map(abs, offset)) <= 0.002, "offsets")
    times = []
    values = []
    for ix, row in enumerate(rows):
        nuisance = 0.0 if calibrated else correction(spec["difference"], bank, k, row)
        means = []
        for side, star in enumerate(pair["stars"]):
            value, total = report(k, row, star)
            scale = 1.0 if calibrated else spec[("left", "right")[side]]
            require(0.5 <= scale <= 1.5, "source scale")
            shift = (
                0.0 if calibrated else (1.0 - 2 * side) * (0.5 * nuisance - offset[ix])
            )
            means.append(
                (scale * value + shift, total * pair.get("g_scale", [1.0, 1.0])[side])
            )
        times.append(row[1])
        values.append(means)
    return times, values


def recompute(pair, calibrated=False):
    d = {}
    for k in pair["response"]:
        t, v = curve(pair, k, calibrated=calibrated)
        d[k] = distance(t, [b[0] - a[0] for a, b in v], GRID[k][3:])
        if k == "scan":
            d["g"] = sqrt(fsum((b[1] - a[1]) ** 2 for a, b in v)) / 0.04
    if not calibrated:
        require(set(d) == set(pair["norm"]), "channel names")
        for k, total in d.items():
            require(abs(total - pair["norm"][k]) < 2.0e-6, "changed separation in " + k)
    return d


def score(d, level=0.01):
    return NormalDist().cdf(d + NormalDist().inv_cdf(level))


def check_orbit(p):
    o = p["orbit"]
    a, b = o["first"], o["second"]
    m = o["comp"]
    size = m * (o["period"] / YEAR / (1 + m)) ** (2 / 3)
    require(0 <= o["ecc"] < 1 and abs(o["a"] - size) < 1.0e-9, "Kepler scale")

    def dot(u, v):
        return fsum(x * y for x, y in zip(u, v, strict=True))

    require(
        abs(dot(a, b)) < 1.0e-9
        and abs(dot(a, a) - size**2) < 1.0e-9
        and abs(dot(b, b) - size**2 * (1 - o["ecc"] ** 2)) < 1.0e-9,
        "Kepler axes",
    )


def check_sector(pair, k):
    """Confirm the whole annual path differs from the specified rotation by a constant."""
    for j, (p, info) in enumerate(zip(pair["stars"], pair["angles"], strict=True)):
        q, angle, sgn = p["q"], info["angle"], info["sign"]
        require(
            abs(q - (0.10 if not j else 0.05)) <= 0.0005
            and sgn in (-1, 1)
            and abs(angle) <= (180 if not j else 3.75),
            "angle class",
        )
        turn = complex(cos(radians(angle)), sin(radians(angle)))
        require(abs(complex(*p["velocity"]) - turn / 180) < 1.0e-13, "direction")
        start = turn * (
            complex(10 / 180, 0.075 * sgn) - 0.10 * receiver(-10.0, "earth")
        )
        require(abs(complex(*p["affine"]) - start) < 0.0005, "path departure")
        o = p["orbit"]
        n = 2 * pi / YEAR
        require(
            o["period"] == YEAR and abs(o["phase"] - (pi / 2 - 93.6 * n)) < 1.0e-12,
            "annual phase",
        )
        s, c = sin(o["delta"]), cos(o["delta"])
        for ca, cb, apparent, ref in (
            (c, s, s, complex(0, sin(radians(5)))),
            (-s, c, c, 1.0 + 0j),
        ):
            row = [
                ca * x + cb * y for x, y in zip(o["first"], o["second"], strict=True)
            ]
            got = (p["lens"] / p["theta"] - q) * complex(*row[:2]) + q * ref
            require(abs(got - turn * 0.1 * ref) < 1.0e-12, "annual matrix")
            depth = cos(radians(5.0)) if ref.imag else 0.0
            require(
                abs(o["ecc"] * apparent - n * DELAY * row[2] + n * DELAY * depth)
                < 1.0e-12,
                "clock",
            )
    h = pair["response"][k]
    rows, bank = schedule(k)
    for sign in (-0.5, 0.5):
        coeff = [
            sign * z + (12 if j % (9 if k == "k2" else 2) == 0 else 0)
            for j, z in enumerate(h["difference"])
        ]
        require(
            hypot(*coeff) < 100
            and min(correction(coeff, bank, k, r) for r in rows) > 1.5,
            "levels",
        )


def verify():
    block = evidence()
    for label, pair in block["examples"].items():
        for p in pair["stars"]:
            check_orbit(p)
        d = hypot(*recompute(pair).values())
        if label in ("velocity", "overlap", "known"):
            for t in range(-365, 366):
                a, b = [source(t, p["orbit"])[1] for p in pair["stars"]]
                require(abs(a - b) < 1.0e-9, "velocities differ")
        if label.startswith("only_"):
            check_sector(pair, label.split("_")[1])
            z = -NormalDist().inv_cdf(RISK / 0.90)
            require(z > d / 2, "likelihood cutoff below one")
            print(
                f"{label:14s} d {d:10.6f}    power with delivery {100 * 0.9 * score(d + 0.00001, RISK / 0.90):.5f}%"
            )
        else:
            print(
                f"{label:14s} d {d:10.6f}    power at 1% {100 * score(d):.5f}%    at search size {100 * score(d, RISK):.5f}%"
            )
    print("Verified eleven artificial comparisons")


if __name__ == "__main__":
    verify()
