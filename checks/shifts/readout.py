"""Independent translation from reported positions in mas and velocities in m/s to decision cells."""

import numpy as np
from .common import require

# Thresholds are cosines. Use atan2 relative to the actual recorded axes.
T3 = np.arccos([0.5, np.sqrt(0.75)])
T6 = np.arccos([0.20, 0.5, 0.75, 0.90, 0.975])
AU = 150 / 1000
TOV = 4740.47 * AU
F = 2 * np.pi * 4740.47


def angle(v, axis, width=3):
    delta = np.angle(v) - np.angle(axis)
    t = np.arctan2(abs(np.sin(delta)), abs(np.cos(delta)))
    return np.array([t < z for z in (T3 if width == 3 else T6)]).sum(axis=0)


def cell(mag, division, count):
    return np.clip(np.floor(mag / division).astype(int), 0, count - 1)


def convert(record):
    x = record["X"] / AU
    old = 1000 * record["vel"]
    ok = record["release"]
    require(np.array_equal(ok, np.isfinite(old)), "old mask")
    v = np.where(ok, old, 1.0 + 0j)
    a, b, c, d = record["sky"] / AU
    L = 1000 * record["rv"]
    norm = np.sqrt(abs(x) * AU) / F
    z0 = np.where(ok, 3 * cell(abs(v) * norm, 0.10, 15) + angle(v, x), 45)
    vel = TOV * (c - a) / 12
    bend = b - (a + c) / 2
    cos_threshold = np.arccos(0.7071)

    def flat(y):
        return cell(abs(y) * norm, 0.04, 40) * 6 + angle(y, x, 6)

    def thin(y, B, w):
        high = (
            240
            + 120 * (abs(B) >= 6 * w)
            + 6 * cell(abs(y) * norm, 0.08, 20)
            + 2 * angle(y, x)
        )
        high += abs(np.cos(np.angle(y) - np.angle(B))) > np.sqrt(0.5)
        return np.where(abs(B) < 2.7 * w, flat(y), high)

    one = TOV * (c - x) / 15
    solo = np.where(
        ok,
        thin(one, one - v, 45.0),
        360 + 3 * cell(abs(one) * norm, 0.08, 20) + angle(one, x),
    )
    dx = a - x - (c - x) * 0.2
    H = abs(L[1] - L[0])
    out = dict(
        early=z0,
        solo=solo,
        plain=flat(vel),
        spectra=4 * z0 + np.sum([H > t for t in [65.0, 140.0, 320.0]], axis=0),
    )
    for label, width in [("", 0.05), ("-noisy", 0.2)]:
        out["two" + label] = thin(
            one, dx, np.hypot(width * np.sqrt(1.04), 0.8 * 0.01 / AU)
        )
        out["bend" + label] = thin(vel, bend, width * np.sqrt(1.5))
    residual = (x - 1.25 * a + 0.25 * c + 1.15838444 * bend) * AU
    comparison = vel + 2073.92685 * AU * bend - v
    near = 1000 * np.where(
        ok, 3.41866754 * residual + 0.00122289718 * comparison, 6.39128331 * residual
    )
    last = (d - 2 * c + b + 1.618033989 * bend) * AU
    far = np.where(
        ok,
        1459.40409 * residual + 0.30410022 * comparison - 1356.90164 * last,
        1881.69982 * residual - 1459.46538 * last,
    )

    def test(j, error, leak):
        Vb = 1.5 * 0.0075**2
        leverage = abs(j - 1000 * leak * bend * AU) ** 2 / (
            error**2 - 1.0e6 * leak**2 * Vb
        )
        size = (abs(bend) / 0.05) ** 2 / 1.5 + leverage
        strength = np.clip((abs(j) / error - 1.3) / 3.3, 0, 1) * 0.94
        strength = np.maximum(
            strength, np.clip((abs(bend) * AU / 0.0091856 - 2) / 7, 0, 1) * 0.65
        )
        corrected = vel - strength * j * (
            1 - 0.33 * np.clip((abs(j) - 240) / 500, 0, 1)
        )
        diff = np.angle(corrected) - np.angle(bend)
        alignment = np.arctan2(abs(np.sin(diff)), abs(np.cos(diff))) < cos_threshold
        coarse = 3 * cell(abs(vel) * norm, 0.08, 20) + angle(vel, x)
        high = (
            6 * cell(abs(corrected) * norm, 0.08, 20)
            + 2 * angle(corrected, x)
            + alignment
        )

        def bins(h):
            u = size + (h / 42.4264) ** 2
            middle = 240 + 60 * (h > 100) + coarse
            strong = np.select(
                [(h > 280) & (size < 100), size > 400, size > 100], [2, 2, 1], 0
            )
            return np.where(
                u < 13, flat(vel), np.where(u < 42, middle, 360 + 120 * strong + high)
            )

        return size, bins

    size, fn = test(near, np.where(ok, 101.884, 122.903), np.where(ok, 7.6359, 9.534))
    _, late = test(far, np.where(ok, 37.0, 39.93), np.where(ok, -1.197, -1.50045))
    out.update(sky=fn(0.0), line=fn(H), late=late(0.0))

    # Use a three-vector frame for the known-zero point comparison.
    M = L.mean(axis=0)
    w = np.stack([vel.real, vel.imag, M])
    ax = np.stack([x.real, x.imag, np.zeros_like(M)])
    g = np.stack([bend.real * AU, bend.imag * AU, (L[0] - L[1]) * 1.5 / 4740.47])
    speed = np.linalg.norm(w, axis=0)
    ang = np.abs(np.einsum("ij,ij->j", w, ax) / abs(x)) / speed
    r = np.abs(np.einsum("ij,ij->j", w, g) / np.linalg.norm(g, axis=0))
    power = size + (H / 42.4264) ** 2
    low = 6 * cell(speed * norm, 0.04, 40) + np.sum(
        [ang > t for t in (0.2, 0.5, 0.75, 0.9, 0.975)], axis=0
    )
    high = (
        240
        + 60 * (power >= 100)
        + 3 * cell(r * norm, 0.06, 20)
        + (ang > 0.5).astype(int)
        + (ang > np.sqrt(0.75))
    )
    out["known"] = np.where(power < 13, low, high)
    return out


def apply(record, labels, key, scores):
    if key == "first":
        return scores[labels["early"]]
    name = (
        "line"
        if key in ("mixed", "drift", "primary", "blend")
        else ("known" if key in ("known", "knownblend") else key)
    )
    return scores[np.where(record["complete"], 46 + labels[name], labels["early"])]
