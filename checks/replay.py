"""Run from the project root with python3 -BS checks/replay.py. No downloads or writes."""

import json
import math
import re
from fractions import Fraction
from pathlib import Path

from check_bounds import audit, insist
from draw import M, graphic, rates


ROOT = Path(__file__).resolve().parent


def expected_cases():
    for name in ("T", "Y"):
        for visits in (1, 4):
            for a in (0.5, 1.0, 2.0):
                yield f"{name}{visits}-{a:g}", (name, visits, a, 0.005, 0.0, 0.0)
    for v in (379, 380, 471, 472):
        yield f"gain-{v}", ("Y", 4, 1.0, v / 100000, 0.0, 0.0)
    for v in (3.7, 3.8, 18.1, 18.2, 20.0):
        yield f"reference-{v:g}", ("Y", 4, 1.0, 0.005, v, 0.0)
    for v in (3, 4, 10, 40, 50):
        yield f"transfer-{v}", ("Y", 4, 1.0, 0.005, 20.0, v / 10000)
    for v in (38, 39):
        yield f"repeat-{v}", ("Y", 1, 1.0, 0.005, v, 0.0)


def verify_rows(table):
    held = dict(expected_cases())
    insist(table.keys() == held.keys(), "case list")
    for label, row in table.items():
        params = tuple(
            row[k] for k in ("key", "passes", "a", "e", "reference", "mismatch")
        )
        insist(
            params == held[label] and row["peak"] == 240 and row["ratio"] == 50, label
        )
        insist(0 < row["lower"] <= row["upper"] < row["lower"] + 0.00036, "gap")
    area = 4 * math.pi * (180 / math.pi) ** 2 * math.sin(math.pi / 18)
    n = math.ceil(area * (3600 / 6.15) ** 2) * 4 * 2 * 9 * 2 * 2
    insist(n == M, "trial scenario")
    data = rates(table)
    for fail, win, ix in (
        ("gain-472", "gain-471", 2),
        ("gain-380", "gain-379", 4),
        ("reference-3.7", "reference-3.8", 2),
        ("reference-18.1", "reference-18.2", 4),
        ("repeat-38", "repeat-39", 4),
        ("transfer-4", "transfer-3", 4),
    ):
        insist(data[fail][ix + 1] < 0.8 < data[win][ix], fail)
    return data


def convolve(u, v):
    out = {}
    for a, p in u.items():
        for b, q in v.items():
            out[a + b] = out.get(a + b, 0) + p * q
    return out


def equality():
    for r in (5, 20, 50, 100):
        for a in (0, 1, 3):
            for y in (Fraction(1), Fraction(1, 10), Fraction(1, 10000)):
                # Offsets are on an integer grid. Keep all mass even at coincidence.
                pair = (
                    {a: Fraction(1, 2), -a: Fraction(1, 2)} if a else {0: Fraction(1)}
                )
                p = y / (2 * r + y)
                triple = {k: (1 - p) * u for k, u in pair.items()}
                triple[0] = triple.get(0, 0) + p
                err = y / (4 * r + y)
                insist((1 + err) * 2 * r == (1 - err) * (2 * r + y), "light")
                left = convolve(pair, triple)
                right = convolve(triple, pair)
                insist(left == right and sum(left.values()) == 1, "same light profile")
                insist(
                    sum(x * x * m for x, m in triple.items()) == (1 - p) * a * a,
                    "variance",
                )


def percentage(low, high):
    if high < 0.00001:
        return f"{100 * low:.5g} to {100 * high:.5g}%"
    if low > 0.99999:
        return ">99.999%"
    return f"{100 * low:.4f} to {100 * high:.4f}%"


def verify_assets(folder, rows):
    # Text checkouts can have platform-specific newlines. The last digits
    # of a computed probability can also vary a little across math libraries.
    insist(
        (folder / "power.svg").read_text(encoding="utf-8") == graphic(rows), "figure"
    )
    html = (folder / "blend.html").read_text(encoding="utf-8")
    entries = re.findall(
        r'<script id="prices" type="application/json">(.*?)</script>', html, re.S
    )
    insist(len(entries) == 1, "calculator block")
    pairs = json.loads(entries[0], object_pairs_hook=list)
    data = rates(rows)
    insist([name for name, _ in pairs] == sorted(data), "calculator cases")
    for name, values in pairs:
        insist(type(values) is list and len(values) == 6, "six values per case")
        for x, want in zip(values, data[name], strict=True):
            insist(
                type(x) in (int, float)
                and math.isclose(x, want, rel_tol=1.0e-11, abs_tol=1.0e-22),
                name,
            )
        insist(0 < values[0] <= values[1], "ordered distances")
        for lo, hi in (values[2:4], values[4:]):
            insist(0 <= lo <= hi <= 1 and (hi < 0.8 or lo >= 0.8), "ordered powers")
        for j in (2, 3, 4, 5):
            insist((values[j] >= 0.8) == (data[name][j] >= 0.8), "verdict")


def main():
    from flash import verify

    verify()
    print("Rebuilding 28 artificial experiments")
    rows = json.loads((ROOT / "bounds.json").read_text(encoding="utf-8"))["rows"]
    equality()
    table = verify_rows(rows)
    proof = audit(ROOT)
    err = max(r["delta"] for r in proof.values())
    print("Largest discrepancy on the distance checks", err)
    verify_assets(ROOT.parent, rows)
    for name in ("Y1-1", "Y4-1", "T4-1", "transfer-3", "transfer-4"):
        left = table[name]
        print(
            name,
            "   ".join(percentage(left[i], left[i + 1]) for i in (2, 4)),
        )
    print(
        "Passed. The two percentage columns use one location and the example search allocation."
    )


if __name__ == "__main__":
    main()
