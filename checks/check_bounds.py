"""Rebuild both gain inequalities from individual pixel integrals using Python only."""

import bisect
import gzip
from hashlib import sha256
import json
from math import erf, fsum, log, sqrt, isfinite
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def insist(ok, message):
    if not ok:
        raise ValueError(message)


def fraction(cell, center, sigma):
    x = (cell - center) / (sqrt(2) * sigma)
    h = 0.5 / (sqrt(2) * sigma)
    return (erf(x + h) - erf(x - h)) / 2


def rows(d, case):
    """For each artificial row return interval and pixel vectors for source, pair and control."""
    p = d["arcsec"]
    h = d["side"] // 2
    peak = case["peak"]
    a = case["a"]
    seq = range(4) if case["passes"] == 4 else [2]
    for visit in seq:
        for band, (low, high, R, width, noise) in enumerate(d["bands"]):
            sd = width / p / sqrt(8 * log(2))
            for step in range(17):
                xc = ((7 * step + 11 * band + 13 * visit + 3) % 31 - 15) / 31
                yc = ((13 * step + 5 * band + 7 * visit + 4) % 29 - 14) / 29
                wl = low + (high - low) * (step + d["phi"][visit]) / 17.0
                central = [fraction(i, xc, sd) for i in range(-h, h + 1)]
                pair = [
                    fraction(i, xc - a / p, sd) + fraction(i, xc + a / p, sd)
                    for i in range(-h, h + 1)
                ]
                for j in range(-h, h + 1):
                    m = wl + (high - low) * j / d["native"]
                    delta = m / R / 2
                    scale = peak * fraction(j, yc, sd) / noise
                    yield (
                        m - delta,
                        m + delta,
                        [v * scale for v in central],
                        [v * scale * case["ratio"] for v in pair],
                    )


def spectrum(d, name, x):
    wl = d["wavelength"]
    y = d[name]
    j = max(0, min(bisect.bisect_right(wl, x) - 1, len(y) - 2))
    t = (x - wl[j]) / (wl[j + 1] - wl[j])
    return (1 - t) * y[j] + t * y[j + 1]


def square(v):
    return fsum(x * x for x in v)


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b, strict=True))


def abs_integral(y0, y1, dx):
    """Trapezoid if no sign change, otherwise split at the interior root."""
    if y0 * y1 >= 0:
        return abs(y0 + y1) * dx / 2
    t = -y0 / (y1 - y0)
    return (t * abs(y0) + (1 - t) * abs(y1)) * dx / 2


def check_case(d, case, scale, codes):
    e = case["e"]
    b = case["mismatch"] * 2
    ref = case["reference"]
    insist(
        0 < e < 1 and 0 <= b < 1 - e and ref >= 0 and case["passes"] in (1, 4),
        "parameters",
    )
    data = list(rows(d, case))
    limits = sorted(set(d["wavelength"]).union(x for rec in data for x in rec[:2]))
    n = len(limits) - 1
    idx = {w: i for i, w in enumerate(limits)}
    insist(case["intervals"] == n and len(codes) == 2 + int(b > 0), "intervals")
    for knot_list, budget in zip(codes, [e, e, b][: len(codes)], strict=True):
        insist(
            len(knot_list) == n
            and all(
                type(x) is int and abs(x) <= round(budget * scale) for x in knot_list
            ),
            "envelope",
        )
    x, y = [[z / scale for z in s] for s in codes[:2]]
    z = [r / scale for r in codes[2]] if b else [0] * n
    f = [spectrum(d, case["key"], v) for v in limits]
    ds = [hi - lo for lo, hi in zip(limits[:-1], limits[1:], strict=True)]
    # Four primitives via direct cumulative integration. The gains are constant per interval.
    primitives = [[0.0] for _ in range(4)]
    for j, h in enumerate(ds):
        t = (f[j] + f[j + 1]) / 2
        for seq, inc in zip(
            primitives,
            [t, (1 + x[j]) * t, x[j] - y[j], x[j] - y[j] + z[j]],
            strict=True,
        ):
            seq.append(seq[-1] + inc * h)
    # Sweep of interval endpoints reconstructs the continuum support function of the residual.
    events = [[] for _ in limits]
    high_sq = []
    low_sq = []
    for lo, hi, center, pair in data:
        left, right = idx[lo], idx[hi]
        w = hi - lo
        norm, peak, amplitude, refamp = [
            (seq[right] - seq[left]) / w for seq in primitives
        ]
        residual = [peak * p + amplitude * u for p, u in zip(center, pair, strict=True)]
        ref_power = square(center) * ref**2
        high_sq.append(square(residual) + refamp * refamp * ref_power)
        # Separate one-dimensional minimization in each row. Test all edges and stationary points.
        q = (1 - e) * norm
        den = square(pair)
        cross = q * dot(center, pair)
        if den > 0:
            candidates = [
                0.0,
                2 * e,
                min(b, 2 * e),
                max(0.0, min(cross / den, b, 2 * e)),
                min(2 * e, max(b, (cross + ref_power * b) / (den + ref_power))),
            ]

            def objective(delta):
                return (
                    square(
                        [q * p - delta * u for p, u in zip(center, pair, strict=True)]
                    )
                    + max(0, delta - b) ** 2 * ref_power
                )

            low_sq.append(min(map(objective, candidates)))
        else:
            low_sq.append(q * q * square(center))
        rc = refamp * ref_power
        du = (dot(pair, residual) + rc) / w
        dv = dot(center, residual) / w
        events[left].append((du, dv, rc / w))
        events[right].append((-du, -dv, -rc / w))
    upper = sqrt(fsum(high_sq))
    weak = sqrt(fsum(low_sq))
    A = B = C = 0.0
    parts = []
    for j, width in enumerate(ds):
        A = fsum([A] + [entry[0] for entry in events[j]])
        B = fsum([B] + [entry[1] for entry in events[j]])
        C = fsum([C] + [entry[2] for entry in events[j]])
        nominal = B * width * (f[j + 1] + f[j]) / 2
        penalty = abs(A) * width + abs_integral(A + B * f[j], A + B * f[j + 1], width)
        parts.append(nominal - e * penalty - b * abs(C) * width)
    score = fsum(parts) / upper
    lower = max(score, weak)
    insist(0 < lower <= upper + 1e-8, "opposing bounds")
    calc = dict(upper=upper, weak=weak, score=score, lower=lower)
    err = max(abs(v - case[k]) for k, v in calc.items())
    insist(all(isfinite(v) for v in calc.values()) and err < 5e-7, str((calc, err)))
    return dict(**calc, delta=err)


def audit(directory=ROOT, verbose=False):
    spec = json.loads((directory / "design.json").read_bytes())
    obj = json.loads((directory / "bounds.json").read_bytes())
    with gzip.open(directory / "gains.json.gz") as f:
        raw = f.read(12_000_001)
    insist(len(raw) <= 12_000_000 and sha256(raw).hexdigest() == obj["sha256"], "gains")
    witness = json.loads(raw)
    insist(
        len(witness) == 28
        and witness.keys() == obj["rows"].keys()
        and obj["scale"] == 10**11,
        "roster",
    )
    proof = {}
    for name, case in obj["rows"].items():
        proof[name] = check_case(spec, case, obj["scale"], witness[name])
        if verbose:
            print(name, "%.7f to %.7f" % (proof[name]["lower"], proof[name]["upper"]))
    return proof


if __name__ == "__main__":
    result = audit(verbose=True)
    print(
        "Checked",
        len(result),
        "cases. Largest absolute discrepancy",
        max(x["delta"] for x in result.values()),
    )
