"""Independently combine the published integrated likelihoods, in a common scale.

Only standard Python is needed. The input contains no epochs or fitted vectors.
"""

from collections import defaultdict
import csv
from hashlib import sha256
import io
import itertools
import json
from math import atan, cos, exp, fsum, isfinite, log, pi, sin, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT / "data/weights.csv"
DIGEST = "3844c051e27b24993c2f87791e213cf05112ee0580641eab8099c4a7ab586992"
GRID = (0.0, 0.004, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 1.0)
NAMES = ("physical", "log")
METHODS = ("net", "particle")
POPULATIONS = ("range", "annual")
MASS = ("below", "outside")
PROB = (1.015**1.12 - 0.985**1.12) / ((1000 / 365.25) ** 1.12 - (100 / 365.25) ** 1.12)
FIELDS = (
    "prior method periods run sign single single_below single_outside binary binary_below "
    "binary_outside window window_below window_outside largest_single largest_binary "
    "ess_single ess_binary"
).split()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def odds(p, ratio):
    require(0 <= p <= 1 and isfinite(ratio) and ratio > 0, "Invalid input")
    return (p * ratio) / ((1 - p) + p * ratio)


def crossing(gap, ratio, level=0.05):
    require(0 < level <= 1 and ratio > 0 and -1 <= gap <= 1, "Invalid target")
    if abs(gap) < level:
        return None
    return level / (level + ratio * (abs(gap) - level))


def population(instant):
    # The published sign integrals are conditional on sign. Both have prior mass 1/2.
    h = defaultdict(list)
    for r in instant:
        for col in FIELDS[5:14]:
            h[col].append(r[col])
        for col in FIELDS[11:14]:
            h[col + r["sign"]].append(r[col])
    return {k: fsum(v) / len(instant) for k, v in h.items()}


def read(path=FILE):
    body = path.read_bytes()
    require(sha256(body).hexdigest() == DIGEST, "Aggregate table changed")
    data = defaultdict(dict)
    rows = csv.DictReader(io.StringIO(body.decode("ascii")))
    require(rows.fieldnames == FIELDS, "Wrong columns")
    for r in rows:
        key = r["prior"], r["method"], r["periods"]
        i, s = int(r["run"]), r["sign"]
        require(
            s in ("-", "+") and i > 0 and (i, s) not in data[key],
            "Repeated run or sign",
        )
        for col in FIELDS[5:]:
            r[col] = float(r[col])
            require(isfinite(r[col]) and r[col] >= 0, "Invalid weight")
        for source in ("single", "binary"):
            require(0 <= r["largest_" + source] <= 1 + 1e-10, "Largest share")
            require(
                0
                <= r[source + "_below"]
                <= r[source + "_outside"] + 1e-10
                <= r[source] + 2e-10,
                "Mass ordering",
            )
        for tail in ("", "_below", "_outside"):
            w, b = r["window" + tail], r["binary" + tail]
            require(
                w <= b + 1.0e-10 and (r["periods"] != "annual" or abs(w - b) < 1.0e-9),
                "Annual subset",
            )
        data[key][i, s] = r
    require(
        set(data) == set(itertools.product(NAMES, METHODS, POPULATIONS)),
        "Missing comparison",
    )
    out = {}
    for key, d in data.items():
        n = len(d) // 2
        require(
            n in (16, 32, 48)
            and set(d) == set(itertools.product(range(1, n + 1), "-+")),
            "Incomplete signed run",
        )
        out[key] = [(d[i, "-"], d[i, "+"]) for i in range(1, n + 1)]
    return out


def quantile(df):
    # For T=sqrt(df) tan(x), the density in x is proportional to cos(x)^(df-1).
    def integral(x):
        a, b = x, sin(x)
        for k in range(2, df):
            a, b = b, ((k - 1) * a + sin(x) * cos(x) ** (k - 1)) / k
        return a if df == 1 else b

    lo, hi = 0.0, 16.0
    goal = 0.95 * integral(pi / 2)
    for _ in range(58):
        mid = (lo + hi) / 2
        if integral(atan(mid / sqrt(df))) < goal:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def summary(blocks, tail, annual):
    k = "_" + tail

    def estimate(parts):
        a = population(list(itertools.chain.from_iterable(parts)))
        s, b = a["single"], a["binary"]
        u, v = a["single" + k] / s, a["binary" + k] / b
        # Compute each probability from the two unnormalized masses directly.
        z = [log(b / s), u, v, v - u]
        z.extend(
            ((1 - p) * a["single" + k] + p * a["binary" + k]) / ((1 - p) * s + p * b)
            - u
            for p in GRID
        )
        for side in "-+":
            for name in ("window", "window" + k):
                z.append(a[name + side] * (PROB if annual else 1.0) / s)
        return z

    n = len(blocks)
    point = estimate(blocks)
    left, right = estimate(blocks[: n // 2]), estimate(blocks[n // 2 :])
    delete = [estimate(blocks[:j] + blocks[j + 1 :]) for j in range(n)]
    factor = quantile(n - 1) * sqrt((n - 1) / n)
    bands = []
    for j, v in enumerate(point):
        leave = [d[j] for d in delete]
        mean = fsum(leave) / n
        half = max(
            abs(left[j] - right[j]) / 2,
            max(abs(x - v) for x in leave),
            factor * sqrt(fsum((x - mean) ** 2 for x in leave)),
        )
        bands.append((v - half, v + half))
    return point, bands


def healthy(blocks):
    for key in ("single", "binary"):
        total = fsum(r[key] for pair in blocks for r in pair)
        if total <= 0 or any(r["ess_" + key] <= 0 for pair in blocks for r in pair):
            return False
        if max(fsum(r[key] for r in pair) for pair in blocks) / total > 0.25:
            return False
        if (
            max(r[key] * r["largest_" + key] for pair in blocks for r in pair) / total
            > 0.01
        ):
            return False
        if (
            fsum(r[key] ** 2 / r["ess_" + key] for pair in blocks for r in pair)
            > total**2 / 400
        ):
            return False
    return True


def union(a, b):
    return [min(a[0], b[0]), max(a[1], b[1])]


def solve(rows, prior, tail, period):
    def evaluate(p):
        data = [rows[prior, method, p] for method in METHODS]
        a, b = [summary(d, tail, p == "annual") for d in data]
        return a[0], b[0], [union(x, y) for x, y in zip(a[1], b[1])], healthy(data[0])

    x, y, band, ok = evaluate(period)
    lo, hi = band[0]
    corrected = True
    if period == "range":
        _, _, narrow, also = evaluate("annual")
        ok = ok and also

        def adjustment(j):
            lows, highs = [], []
            for i in (j, j + 2):
                lows.append(max(0.0, narrow[i][0]) - max(0.0, band[i][1]))
                highs.append(max(0.0, narrow[i][1]) - max(0.0, band[i][0]))
            return [fsum(lows), fsum(highs)]

        plus = adjustment(4 + len(GRID))
        extra = adjustment(5 + len(GRID))
        corrected = exp(lo) + plus[0] > 0
        if corrected:
            band[0] = union(band[0], (log(exp(lo) + plus[0]), log(exp(hi) + plus[1])))
            for j, p in [(3, 1.0)] + list(enumerate(GRID, 4)):
                values = []
                for old, start, ratio, added, piece in itertools.product(
                    band[j], band[1], [exp(lo), exp(hi)], plus, extra
                ):
                    # Replace the annual mass contribution and normalize the whole mixture again.
                    base = 1 - p + p * ratio
                    values.append(
                        ((start + old) * base + p * piece) / (base + p * added) - start
                    )
                band[j] = union(band[j], (min(values), max(values)))
    stable = corrected and ok and max(abs(t - x[0]) for t in band[0]) <= 0.25
    curve = []
    for j, p in enumerate(GRID, 4):
        a, b = band[j]
        verdict = "unresolved"
        if stable and max(x[j] - a, b - x[j]) <= 0.01:
            if a >= 0.05:
                verdict = "up"
            elif b <= -0.05:
                verdict = "down"
            elif max(abs(a), abs(b)) < 0.05:
                verdict = "below"
        curve.append((p, x[j], a, b, verdict))
    lower, upper = band[3]
    big = min(1.0, max(abs(lower), abs(upper)))
    small = max(0.0, lower, -upper)
    interval = (
        [crossing(big, exp(band[0][1])), crossing(small, exp(band[0][0]))]
        if corrected
        else None
    )
    return dict(
        single=x[1],
        binary=x[2],
        ratio=exp(x[0]),
        particle_ratio=exp(y[0]),
        particle_single=y[1],
        particle_binary=y[2],
        diagnostics=stable,
        annual_check=corrected,
        logratio_band=band[0] if corrected else None,
        switch=crossing(x[3], exp(x[0])) if corrected else None,
        interval=interval,
        curve=curve if corrected else None,
    )


def all_cases():
    data = read()
    return {
        "/".join(key): solve(data, *key)
        for key in itertools.product(NAMES, MASS, POPULATIONS)
    }


def illustration():
    # Different lens masses can be favored by different parts of a source prior.
    def change(w):
        a, b, c = w
        evidence = 9 * a + b + c
        return (0.5 * (9 * a + b - c)) / (evidence + a + b + c)

    expected = (9 / 28, 3 / 8, 19 / 52, 5 / 16)
    for w, v in zip(((1, 1, 1), (2, 1, 1), (2, 2, 1), (1, 2, 1)), expected):
        require(abs(change(w) - v) < 1.0e-12, "Three-state example")
    require(
        abs(0.05 * 0.996 / (0.004 * 0.95) - 13.105263157894736) < 1.0e-11,
        "Prior odds price",
    )


def distortion(row):
    """Conditional calculation with the three supplied aggregate bounds in the note."""
    d, p = 0.05, 0.004
    u, v, R = row["single"], row["binary"], row["ratio"]
    target = d * (1 - p) / p
    q = 1.0 - u - d
    require(q > 0 and v > 0 and target > R * (v - u - d), "Expected marginal change")
    eps = 1.0e-7
    radius = sqrt(2 * (140.0 - log(eps * target / q)))
    require(0 < radius < 980, "Brightness separation")
    volume = 2 * radius**3 / (3 * 30**2 * 200 * (980 - radius) * log(10**1.6))
    lost = target * (eps + (1.0 - eps) * volume)
    gap = target - R * (v - u - d)
    require(lost < q * R * v, "Clipping bound inconclusive")
    return 1 + gap / (q * R * v), 1 + gap / (q * R * v - lost)


def missed_increase(row, p, d=0.05):
    """First missing share for an upward change, when all of it should be binary."""
    u, v = row["single"], row["binary"]
    w = odds(p, row["ratio"])
    before = w * (v - u)
    require(0 < p < 1 and 0 < d < 1 and before < d < 1 - u, "No interior price")
    fraction = (d - before) / (1.0 - u - before)
    # If even the recovered single share at this price is at least u,
    # adding any unfavorable single evidence instead cannot improve the change.
    a = (1.0 - fraction) * (1.0 - w)
    require(a >= u, "A mixture of missed states may do better")
    completed = (1 - fraction) * ((1 - w) * u + w * v) + fraction
    require(abs(completed - u - d) < 1.0e-10, "Completed probability")
    return fraction


def audit():
    illustration()
    results = all_cases()
    lo, hi = distortion(results["physical/outside/range"])
    print("Selection factor using central inputs, %.4f to %.4f" % (lo, hi))
    for name in ("outside", "below"):
        row = results["physical/" + name + "/range"]
        for chance in (0.004, 0.1):
            print(
                "Missing share for an increase, %s with %.1f%% prior, %.4f%%"
                % (name, 100 * chance, 100 * missed_increase(row, chance))
            )
    for name, d in results.items():
        print(
            name,
            "ratio %.5g   single %.5g   binary %.5g"
            % (d["ratio"], d["single"], d["binary"]),
        )
        if d["curve"]:
            for p, v, a, b, status in d["curve"]:
                e = odds(p, d["ratio"]) * (d["binary"] - d["single"])
                require(abs(v - e) < 1.0e-10, "Mixture formula")
                if p in (0.004, 0.1):
                    print(
                        "  %6.2f%% prior   %+.5g points   [%+.5g, %+.5g]   %s"
                        % (100 * p, 100 * v, 100 * a, 100 * b, status)
                    )
        else:
            print("  Annual substitution is indeterminate")
    print("Checked eight conditional curves and the three-state example.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--json"]:
        print(json.dumps(all_cases(), sort_keys=True, allow_nan=False))
    elif not sys.argv[1:]:
        audit()
    else:
        raise ValueError("Use --json or no arguments")
