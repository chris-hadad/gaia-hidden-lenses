"""Two artificial annual passages. Fit the stellar motion independently at each mask."""

from dataclasses import dataclass
import json
from math import ceil, cos, fsum, hypot, pi, sin, sqrt
from pathlib import Path
from statistics import NormalDist

YEAR = 365.25
A = 8.144 * 0.11 * 90
N = NormalDist()
LIMIT = N.inv_cdf(0.95)
SIGMA = 0.20


@dataclass(frozen=True)
class Example:
    b: float
    c: float
    change: float
    dates: dict


CASES = {
    "tie": Example(
        0.001,
        200,
        0,
        {
            "nominal": [-840, -63, -14, 14, 364, 770],
            "hedge": [-882, -56, -35, 7, 378, 770],
            "spare": [-882, -441, -28, 0, 378, 742],
        },
    ),
    "edge": Example(
        1,
        190,
        -20,
        {
            "nominal": [-847, -63, -14, 14, 364, 763],
            "hedge": [-882, -49, -42, 7, 378, 770],
            "spare": [-882, -441, -28, 0, 378, 749],
        },
    ),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def dot(x, y):
    return fsum(a * b for a, b in zip(x, y, strict=True))


def subtract(x, y, scale):
    return [a - scale * b for a, b in zip(x, y, strict=True)]


def project(rows, s):
    """Twice-reorthogonalized Gram–Schmidt. Keep only independent directions."""
    basis = []
    for col in zip(*rows, strict=True):
        v = list(col)
        for _ in range(2):
            for q in basis:
                v = subtract(v, q, dot(v, q))
        size = sqrt(dot(v, v))
        if size > 1e-11:
            basis.append([a / size for a in v])
    out = list(s)
    for _ in range(2):
        for q in basis:
            out = subtract(out, q, dot(out, q))
    return out


def position(t, case, fraction):
    phase = 2 * pi * t
    return (
        180 * t + case.b * (1 - 2 * fraction) - 90 * sin(phase),
        case.c + fraction * case.change + 40 * cos(phase),
    )


def shift(x, y):
    r = hypot(x, y)
    scale = (hypot(r, 2 * sqrt(A)) - r) / (2 * r)
    return x * scale, y * scale


def peak(case, fraction):
    """Scan the entire interval and polish the best daily bracket by bisection of its slope."""

    def slope(t):
        x, y = position(t, case, fraction)
        return x * (180 - 180 * pi * cos(2 * pi * t)) - 80 * pi * sin(2 * pi * t) * y

    steps = ceil(2.5 * YEAR)
    j = min(range(-steps, steps + 1), key=lambda j: hypot(*position(j / YEAR, case, fraction)))
    left, right = (j - 2) / YEAR, (j + 2) / YEAR
    require(slope(left) < 0 < slope(right), "Unexpected boundary or stationary point")
    for _ in range(58):
        middle = (left + right) / 2
        if slope(middle) > 0:
            right = middle
        else:
            left = middle
    return (left + right) / 2


def score(case, rule, fraction=1.0, omit=None, resolution=150.0):
    require(
        rule in case.dates
        and 0 <= fraction <= 1
        and (omit is None or omit in range(6))
        and resolution >= 0,
        "Bad experiment setting",
    )
    t0 = peak(case, 0)
    rows, old, new, lost = [], [], [], []
    for i, day in enumerate(case.dates[rule]):
        t = t0 + day / YEAR
        a, b = position(t, case, 0)
        x, y = position(t, case, fraction)
        phase = 2 * pi * t
        require(sqrt(1 - (4 / 9) ** 2) * cos(phase) <= 0.5 and hypot(a, b) > 150, "Illegal booking")
        if hypot(x, y) <= resolution or omit == i:
            lost.append(i)
            continue
        rows += [[1.0, 0.0, t, 0.0, sin(phase)], [0.0, 1.0, 0.0, t, -(4 / 9) * cos(phase)]]
        old.extend(shift(a, b))
        new.extend(shift(x, y))
    p, q = project(rows, old), project(rows, new)
    norm = sqrt(dot(p, p))
    signed = dot(p, q) / norm if norm > 1e-10 else 0.0
    known = sqrt(dot(q, q))
    return dict(signed=signed, known=known, power=N.cdf(signed / SIGMA - LIMIT), lost=lost)


def equality():
    # A general two-coordinate displacement. Only north is nonzero.
    lo, hi = 3.0, 5.0

    def amplitudes(z):
        d = 2 * (1 + 4 + z * z)
        return [sqrt(5 / 6 - t * t / d) for t in (1.0, 2.0, z)]

    for _ in range(60):
        z = (lo + hi) / 2
        a, b, c = amplitudes(z)
        if z * c > a + 2 * b:
            hi = z
        else:
            lo = z
    t = [-0.5, -1.0, -z / 2, 0.5, 1.0, z / 2]
    signal = [-a, -b, c, a, b, -c]
    values = []
    for drop in [None, *range(6)]:
        rows, s = [], []
        for j, v in enumerate(t):
            if j != drop:
                rows += [[1.0, 0.0, v, 0.0, cos(2 * pi * v)], [0.0, 1.0, 0.0, v, 0.0]]
                s.extend([0.0, signal[j]])
        h = project(rows, s)
        values.append(dot(h, h))
    return z, values


def certificate(name, w):
    """Check both a real allocation and one rival valid at every available date."""
    key, label = name.split("-")
    case = CASES[key]
    offset = peak(case, 0.0)
    fraction = {"earlier": 0.0, "revised": 1.0}[label]
    require(
        set(w) == {"days", "precision", "line"}
        and 1 <= len(w["days"]) <= 6
        and len(w["line"]) == 5
        and len(set(w["days"])) == len(w["days"]),
        "Bad witness",
    )
    plan = dict(zip(w["days"], w["precision"], strict=True))
    require(min(plan.values()) > 0 and abs(fsum(plan.values()) - 6.0) < 1.0e-9, "Time budget")
    x, y = [], []
    largest = 0.0
    for j in range(-130, 131):
        day = 7 * j
        t = offset + day / YEAR
        a, b = position(t, case, fraction)
        angle = 2 * pi * t
        if hypot(a, b) <= 150 or sqrt(1 - (4 / 9) ** 2) * cos(angle) > 0.5:
            continue
        s = shift(a, b)
        matrix = [[1.0, 0.0, t, 0.0, sin(angle)], [0.0, 1.0, 0.0, t, -(4 / 9) * cos(angle)]]
        gap = hypot(*(f - dot(row, w["line"]) for f, row in zip(s, matrix, strict=True)))
        largest = max(largest, gap)
        if day in plan:
            weight = sqrt(plan.pop(day) * 6 / fsum(w["precision"]))
            x.extend([[v * weight for v in row] for row in matrix])
            y.extend([v * weight for v in s])
    require(not plan, "Ineligible appointment")
    lower = hypot(*project(x, y))
    upper = sqrt(6.0) * largest
    require(-1.0e-9 <= upper - lower < 1.0e-7, "Bounds too far apart")
    return lower, upper


def witnesses():
    return json.loads((Path(__file__).resolve().parents[1] / "data/schedules.json").read_text())


def audit():
    for name, case in CASES.items():
        moved = YEAR * (peak(case, 1) - peak(case, 0))
        print(f"{name}   change of closest date {moved:.2f} days")
        for rule in case.dates:
            old = score(case, rule, 0)
            final = score(case, rule)
            left = min(score(case, rule, 0, j)["known"] ** 2 for j in range(6))
            require(left <= 0.75 * old["known"] ** 2 + 1e-10, "Deletion bound")
            print(
                f"{rule:8}  {6 - len(final['lost'])}/6 usable   "
                f"power {old['power']:.6f} to {final['power']:.6f}"
            )
    require(abs(score(CASES["tie"], "nominal")["power"] - 0.809336) < 0.000002, "Near-tie")
    for key, n, want in [("nominal", 4, 0.566264), ("hedge", 5, 0.823308)]:
        result = score(CASES["edge"], key)
        require(
            len(result["lost"]) == 6 - n and abs(result["power"] - want) < 0.000002, "Lost visits"
        )
    z, vals = equality()
    require(
        max(abs(x - y) for x, y in zip(vals, [4.0] + [3.0] * 6, strict=True)) < 1e-10,
        "Sharp example",
    )
    print(f"One lost visit   information 4 to 3 for every omission at z = {z:.9f}")
    tests = witnesses()
    require(set(tests) == {"tie-earlier", "tie-revised", "edge-earlier", "edge-revised"}, "Cases")
    for name, w in tests.items():
        lo, hi = certificate(name, w)
        print(
            f"{name:14}  flexible time   {lo:.7f} to {hi:.7f} mas   power {N.cdf(lo / SIGMA - LIMIT):.6f}"
        )


if __name__ == "__main__":
    audit()
