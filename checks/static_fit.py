"""Prove a finite obstruction on the two original stars, using exact arithmetic.

Allow a separate straight line in clock time on every visit. A correction
per detector is shared by all visits in one telescope and row. Test each
pair of visits in a cell by independent row elimination with intervals.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

from gaia import PAIRS, require
import strips
import windows

EPS = F(1, 5)  # mas per detector


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def inverse(matrix):
    n = len(matrix)
    rows = [list(r) + [F(k == j) for k in range(n)] for j, r in enumerate(matrix)]
    for i in range(n):
        index = next((j for j in range(i, n) if rows[j][i]), None)
        if index is None:
            return None
        rows[i], rows[index] = rows[index], rows[i]
        a = rows[i][i]
        rows[i] = [v / a for v in rows[i]]
        for j in range(n):
            if i == j:
                continue
            a = rows[j][i]
            rows[j] = [v - a * u for v, u in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def feasible(matrix, y, err):
    """Return an exact solution or an explicit violated interval.

    For each basis of rows use their allowed intervals to bound every
    other row. A disjoint interval proves infeasibility. To demonstrate
    feasibility it suffices to exhibit one simultaneous fit.
    """
    n = len(matrix[0])
    bases = []
    for keys in combinations(range(len(matrix)), n):
        inv = inverse([matrix[i] for i in keys])
        if inv is None:
            continue
        values = [y[i] for i in keys]
        radii = [err[i] for i in keys]
        for j, row in enumerate(matrix):
            if j in keys:
                continue
            recipe = [dot(row, col) for col in zip(*inv)]
            ref = [matrix[i] for i in keys]
            require([dot(recipe, t) for t in zip(*ref)] == row, "Invalid linear combination")
            if abs(y[j] - dot(recipe, values)) > err[j] + dot(map(abs, recipe), radii):
                return None
        bases.append((inv, values, radii))
    for inv, v, r in bases:
        for signs in product((-1, 1), repeat=n):
            rhs = [u + s * d for u, s, d in zip(v, signs, r)]
            candidate = [dot(row, rhs) for row in inv]
            if all(abs(dot(row, candidate) - t) <= d for row, t, d in zip(matrix, y, err)):
                return candidate
    raise ValueError("No certificate found")


def compatible(first, second, in_mas):
    """Columns are intercept and slope in each visit, with a shared offset eliminated."""
    matrix, y, err = [], [], []
    for j in sorted(first.keys() & second.keys()):
        t, a, d = first[j]
        u, b, e = second[j]
        if in_mas:
            matrix.append([d, d * t, -e, -e * u])
            y.append(a * d - b * e)
            err.append(2 * EPS)
        else:
            # One intercept is redundant in this convention.
            matrix.append([F(1), F(t), F(-u)])
            y.append(a - b)
            err.append(EPS / d + EPS / e)
    fit = feasible(matrix, y, err)
    if fit is None:
        return False
    if not in_mas:
        fit.insert(2, F(0))
    # Lift the solution back to all original detectors, including unpaired ones.
    for j in first.keys() | second.keys():
        intervals = []
        for row, offset, slope in ((first, fit[0], fit[1]), (second, fit[2], fit[3])):
            if j not in row:
                continue
            t, a, d = row[j]
            residual = a - offset - slope * t
            m, r = (d * residual, EPS) if in_mas else (residual, EPS / d)
            intervals.append((m - r, m + r))
        require(max(v[0] for v in intervals) <= min(v[1] for v in intervals), "No joint offset")
    return True


def calendar(folder):
    result = defaultdict(list)
    for key, (mid, duration) in strips.CLOCKS.items():
        al, images, g = strips.supplied(folder, key, PAIRS[key][0])
        repeated = strips.duplicates(al, g)
        for tid in sorted(al):
            a = al[tid]
            if (
                not strips.available(tid, al, images, repeated)
                or abs(strips.epoch(a) - mid) > 2 * duration
            ):
                continue
            r = images[tid]
            observations = {}
            for j in range(2, 10):
                triple = windows.points(a, r, j)
                if not triple or a["gates"][j]:
                    continue
                d = F(r["sample_size_al"][j])
                i = (F(a["centroid_pos_al"][j]) - F(r["sample_pos_al"][j])) / d
                observations[j] = (triple[1] - a["obs_time_tcb"][2], triple[2] + i, d)
            if 2 in observations and 8 in observations:
                result[strips.cell(tid)].append(observations)
    require(
        len(result) == 14
        and sum(map(len, result.values())) == 50
        and sum(len(v) for rows in result.values() for v in rows) == 393,
        "Unexpected development sample",
    )
    return result


def proof(folder):
    for (f, r), rows in sorted(calendar(folder).items()):
        stats = {}
        for scale, in_mas in (("sample", False), ("mas", True)):
            ok = {
                (i, j)
                for i, j in combinations(range(len(rows)), 2)
                if compatible(rows[i], rows[j], in_mas)
            }
            # In these 14 cells no three visits have all three edges.
            # Thus a compatible pair, if one exists, is a largest set.
            for group in combinations(range(len(rows)), 3):
                require(any(k not in ok for k in combinations(group, 2)), "Unresolved three-way fit")
            stats[scale + "_pairs"] = len(ok)
            stats[scale + "_maximum"] = 2 if ok else 1
        yield dict(
            telescope=f, row=r, visits=len(rows), pairs=len(rows) * (len(rows) - 1) // 2, **stats
        )


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -BS checks/static_fit.py RAW_FOLDER")
    rows = list(proof(Path(sys.argv[1])))
    require(strips.encoded(rows) == (strips.DATA / "static_fit.csv").read_bytes(), "Changed offset fit")
    for label in ("sample", "mas"):
        print(label, "maximum at 0.2 mas", sum(r[label + "_maximum"] for r in rows), "of 50 visits")
