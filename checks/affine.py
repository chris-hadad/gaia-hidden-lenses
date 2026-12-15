"""How well can a free clock offset and rate align a whole visit?

Only the two original published cases. The implementation uses slope
intervals between all pairs, independently of the three-point formula.
"""

from itertools import combinations
from statistics import median

import windows
import strips
from gaia import PAIRS, require


def radius(records):
    """Each tuple gives time, observation in samples, and positive mas per sample."""
    ordered = sorted(records)
    slopes = []
    for (a, x, p), (b, y, q) in combinations(ordered, 2):
        require(b > a and p > 0 and q > 0, "Bad clock inputs")
        slopes.append(((y - x) / (b - a), (1 / p + 1 / q) / (b - a)))
    require(len(slopes) >= 3, "Need at least three observations")
    r = max(abs(u - v) / (s + t) for (u, s), (v, t) in combinations(slopes, 2))
    # Intersect all slope intervals and check an actual intercept.
    low = max(u - r * s for u, s in slopes)
    high = min(u + r * s for u, s in slopes)
    b = (low + high) / 2
    a = max(x - b * t - r / p for t, x, p in ordered)
    attained = max(abs(y - a - b * t) * p for t, y, p in ordered)
    require(abs(attained - r) < 1e-7, "No affine witness at this radius")
    return r


def clocks(folder):
    groups = {(k, j): [] for k in ("early", "between", "late") for j in (2, 1)}
    for key, (t0, duration) in strips.CLOCKS.items():
        al, im, g = strips.supplied(folder, key, PAIRS[key][0])
        repeated = strips.duplicates(al, g)
        for t in sorted(al):
            if not strips.available(t, al, im, repeated):
                continue
            a, m = al[t], im[t]
            u = abs(strips.epoch(a) - t0) / duration
            era = "early" if u <= 2 else ("late" if u > 3 else "between")
            ok = {}
            for j in range(1, 10):
                point = strips.af1(a, m) if j == 1 else windows.points(a, m, j)
                if point and not a["gates"][j]:
                    ok[j] = point
            if not {2, 8} <= ok.keys():
                continue
            for start in (1, 2):
                rows = []
                for j, (index, ns, c) in ok.items():
                    if j < start:
                        continue
                    # Removing a known linear function does not change the
                    # optimum and keeps the floating-point arithmetic local.
                    dt = ns - ok[2][1]
                    y = index + (c - ok[2][2]) - dt / strips.TDI
                    rows.append((dt, y, m["sample_size_al"][j]))
                if len(rows) >= 3:
                    groups[era, start].append(radius(rows))
    for (era, start), values in groups.items():
        require(values, "Empty calendar")
        yield dict(
            period=era,
            first=start,
            visits=len(values),
            minimum_mas=f"{min(values):.6f}",
            median_mas=f"{median(values):.6f}",
            maximum_mas=f"{max(values):.6f}",
            within_02=sum(r <= 0.2 for r in values),
        )


if __name__ == "__main__":
    from pathlib import Path
    import sys

    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -BS checks/affine.py RAW_FOLDER")
    data = strips.encoded(list(clocks(Path(sys.argv[1]))))
    require(data == (strips.DATA / "affine.csv").read_bytes(), "Changed affine fit")
    print(data.decode("ascii").strip())
