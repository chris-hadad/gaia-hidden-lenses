"""Synthetic two-star copies of a point lens. No catalogue or optional packages needed."""

from fractions import Fraction as Q
from itertools import product
import math


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prices(radius, impact, span, limit):
    """Least half swing at the two extremal constructions on [-span, span]."""
    require(all(math.isfinite(x) for x in (radius, impact, span, limit)), "Finite design required")
    a = impact**2 + 2
    require(impact and radius > 0 and limit > 0 and span >= math.sqrt(a), "Unsupported design")
    speed = math.hypot(span, impact)
    even = 0.5 * radius * speed / limit * (1 / a - 1 / (span**2 + a))
    odd = radius * math.hypot(1, impact * span / a) / (2 * limit * math.sqrt(a))
    return even, odd


def copy(time, branch="cross", *, radius=4.0, impact=0.5, span=6.0, limit=25.0):
    """Construct both stellar positions and fluxes at this instant."""
    even, odd = prices(radius, impact, span, limit)
    require(-span <= time <= span, "Outside interval")
    a = impact**2 + 2
    r2 = time * time + impact * impact
    den = r2 + 2
    total = den / math.sqrt(r2 * (r2 + 4))
    if branch == "cross":
        scale = limit / math.hypot(1, impact * span / a)
        gap = (scale, -scale * impact * time / a)
        midpoint = (0.0, radius * impact / a)
        fraction = 0.5 + radius * time / (scale * den)
        half = odd
    elif branch == "peak":
        scale = limit / math.hypot(span, impact)
        gap = (scale * time, scale * impact)
        centre = 0.5 * radius / scale * (1 / a + 1 / (a + span**2))
        midpoint = tuple(centre * z for z in gap)
        fraction = 0.5 + radius / (scale * den) - centre
        half = even
    else:
        raise ValueError("Unknown copy")
    require(half <= 0.5 and 0 <= fraction <= 1, "A negative intensity would be required")
    left, right = [tuple(p + side * z for p, z in zip(midpoint, gap)) for side in (-0.5, 0.5)]
    first, second = total * (1 - fraction), total * fraction
    measured = tuple((first * x + second * y) / (first + second) for x, y in zip(left, right))
    lens = (radius * time / den, radius * impact / den)
    return dict(
        lens=lens,
        measured=measured,
        first=first,
        second=second,
        total=total,
        left=left,
        right=right,
        fraction=fraction,
        half=half,
    )


def rational_family():
    """Verify coefficients after clearing denominators, including both impact signs."""
    count = 0
    for u, p, q in product((Q(-2), Q(-1, 2), Q(1, 3), Q(1), Q(7, 4)), range(-5, 6), range(-5, 6)):
        if not p and not q:
            continue
        a = 2 + u * u
        J = a * p * p + q * q
        # Coordinates of b*J/r and the two coefficients of g in increasing degree.
        for offset, g0, g1, wanted in (
            (-p * q, q, p, (0, J, 0)),
            (u * q * q / a, u * p, -u * q / a, (u * J, 0, 0)),
        ):
            # b J D / r + (a p + q t) g
            got = (a * offset + a * p * g0, a * p * g1 + q * g0, offset + q * g1)
            require(got == wanted, "Polynomial identity")
            count += 1
    return count


def extra_spectra():
    """Four distinct colours, all triples noncollinear. No weight mismatch."""
    # Component offsets are in units of 1/100 mas, colours in units of .01.
    colours = ((59, 75), (99, 75), (79, 55), (79, 95))
    for time in (Q(-6), Q(-3, 2), Q(0), Q(7, 4), Q(6)):
        u = Q(1, 2)
        r2 = time * time + u * u
        d = r2 + 2
        weights = (r2 / (2 * d), r2 / (2 * d), 1 / d, 1 / d)
        positions = ((4, 2), (-4, -2), (200 * time - 2, 200 * u + 4), (200 * time + 2, 200 * u - 4))
        require(min(weights) > 0 and sum(weights) == 1, "Four intensities")
        for j, v in enumerate((time, u)):
            require(sum(w * p[j] for w, p in zip(weights, positions)) == 400 * v / d, "Four centres")
            require(sum(w * c[j] for w, c in zip(weights, colours)) == (79, 75)[j], "Four colours")


def annual_rank(amplitude):
    """Eleven exact simultaneous vector measurements with a projected circular orbit."""
    x, y = Q(1), Q(0)
    rows = []
    for j in range(-5, 6):
        t = Q(j, 2)
        px, py = x, 3 * y / 5
        a, b = t + amplitude * px, Q(1, 2) + amplitude * py
        d = 2 + a * a + b * b
        rows.append(
            [d * v for v in (1, t, t * t, px, py, t * px, t * py)]
            + [-b, a, -b * t, a * t, a * py - b * px]
        )
        x, y = (3 * x - 4 * y) / 5, (4 * x + 3 * y) / 5

    # Column ranks on prefixes and the full matrix by rational row reduction.
    def rank(block):
        pivots = {}
        for row in block:
            v = row[:]
            for col, pivot in sorted(pivots.items()):
                v = [a - v[col] * b for a, b in zip(v, pivot)]
            if any(v):
                first = next(j for j, g in enumerate(v) if g)
                pivots[first] = [g / v[first] for g in v]
        return len(pivots)

    return rank([v[:7] for v in rows]), rank([v[7:] for v in rows]), rank(rows)


def audit():
    count = rational_family()
    extra_spectra()
    require(annual_rank(Q(0)) == (7, 4, 10) and annual_rank(Q(1, 10)) == (7, 4, 11), "Parallax ranks")
    error = 0.0
    for branch, sign, j in product(("peak", "cross"), (-1, 1), range(-600, 601)):
        v = copy(j / 100, branch, impact=sign * 0.5)
        require(
            min(v["first"], v["second"]) > 0 and math.dist(v["left"], v["right"]) <= 25 + 1e-12,
            "Positive, bounded pair",
        )
        error = max(
            error, math.dist(v["lens"], v["measured"]), abs(v["total"] - v["first"] - v["second"])
        )
    even, odd = prices(4, 0.5, 6, 25)
    require(
        abs(odd - 4 / 45) < 1e-12 and abs(even - 0.20148027530528284) < 1e-12 and error < 1e-12,
        "Reference copy",
    )
    print("Full-track identities verified", count, "rational polynomial checks")
    print(f"Half-ranges {even:.9f} and {odd:.9f}, maximum arithmetic error {error:.3g}")
    print(
        f"At contrast 0.25 and equal weights across instruments, the smallest maximum colour change is {odd * 0.25:.9f}."
    )
    print("Four distinct fixed colours can reproduce the total colour and both positions.")
    print("Synthetic annual parallax changes the determinant rank from 10 to 11.")


if __name__ == "__main__":
    audit()
