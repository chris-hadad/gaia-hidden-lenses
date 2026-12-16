"""Recompute aggregate forecast comparisons from public inputs, with no network calls."""

import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import hashlib
import json
from math import cos, sin, radians, hypot, pi, asin
from pathlib import Path
import struct
from urllib.parse import urlencode
from xml.etree import ElementTree as ET

FIELDS = (
    "event_id lens_id ob_id lens_ra lens_dec lens_pmra lens_pmdec lens_parallax "
    "lens_phot_g_mean_mag ob_ra ob_dec ob_pmra ob_pmdec ob_parallax ob_phot_g_mean_mag "
    "ob_displacement_ra_doubled ob_displacement_dec_doubled mass err_mass theta_e err_theta_e "
    "tca dist l2_tca l2_err_tca l2_dist l2_err_dist l2_shift_plus l2_shift l2_shift_lum"
).split()
QUERY = "SELECT " + ",".join(FIELDS) + " FROM plc3.data ORDER BY event_id"
URL = "https://dc.g-vo.org/tap/sync?" + urlencode(
    dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable/td", MAXREC=5000, QUERY=QUERY)
)
TABLE = Path(__file__).resolve().parents[1] / "data/conventions.csv"
VALUES = "66d7374210da3d0cb17de34d0822998e6ff719872a95e05ba41a24ad83e61c48"
KERNEL = "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
MAS = 648000000 / pi
TYPES = ["nonnegative", "negative", "displacement", "zero"]
COUNTS = "rows changed closer reversed over_ten any_distance old_above new_above crossed".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def identifiers(rows):
    for key, n in (("event_id", 4842), ("lens_id", 3791), ("ob_id", 4818)):
        require(len({r[key] for r in rows}) == n, "Catalogue key count changed")
    for row in rows:
        for k in ("lens_id", "ob_id"):
            s = row[k]
            require(
                s.isdecimal() and 0 < int(s) < 2**63 and str(int(s)) == s, "Source ID is not exact"
            )
    require(len({frozenset([r["lens_id"], r["ob_id"]]) for r in rows}) == 4842, "Repeated pair")


def parse(data):
    require(b"<!DOCTYPE" not in data.upper() and b"<!ENTITY" not in data.upper(), "Unexpected XML")
    root = ET.fromstring(data)
    status = [
        node.get("value")
        for node in root.iterfind(".//{*}INFO")
        if node.get("name", "").upper() == "QUERY_STATUS"
    ]
    require(status and set(status) == {"OK"}, "TAP error or overflow")
    tables = root.findall(".//{*}TABLE")
    require(len(tables) == 1, "Expected one table")
    tab = tables[0]
    fields = tab.findall("{*}FIELD")
    names = [f.get("name") for f in fields]
    require(names == FIELDS, "Use the exact column projection")
    for k, f in zip(names, fields):
        if k in ("lens_id", "ob_id"):
            require(f.get("datatype") == "long", "Identifier precision")
        if k.endswith(("_ra", "_dec")):
            require(f.get("unit") == "deg" and f.get("datatype") == "double", "Position type")
        if k.endswith(("pmra", "pmdec")):
            require(f.get("unit") == "mas/yr", "Proper-motion scale")
        if k in {
            "l2_dist",
            "theta_e",
            "lens_parallax",
            "ob_parallax",
            "l2_shift_plus",
            "ob_displacement_ra_doubled",
            "ob_displacement_dec_doubled",
        }:
            require(f.get("unit") == "mas", "Angular scale")
        if k in ("l2_tca", "l2_err_tca"):
            require(f.get("unit") == "yr", "Time units")
        if k == "mass":
            require(f.get("unit") == "solMass", "Mass units")
    rows = []
    body = tab.find("{*}DATA/{*}TABLEDATA")
    require(
        body is not None and len(body) == 4842 and tab.get("nrows", "4842") == "4842",
        "Incomplete input",
    )
    for cells in body:
        require(len(cells) == len(names), "Ragged catalogue row")
        rows.append(dict(zip(names, ((v.text or "").strip() for v in cells))))
    identifiers(rows)
    payload = (
        json.dumps(sorted(rows, key=lambda r: r["event_id"]), sort_keys=True, separators=(",", ":"))
        + "\n"
    )
    require(
        hashlib.sha256(payload.encode()).hexdigest() == VALUES,
        "The returned fields changed. Check the version and serialization before comparing.",
    )
    return rows


class Ephemeris:
    """Read only the three verified type-2 segments needed from JPL's DE440s."""

    def __init__(self, path):
        require(path.stat().st_size == 32726016, "Expected the compact planetary kernel")
        self.data = path.read_bytes()
        require(hashlib.sha256(self.data).hexdigest() == KERNEL, "Different planetary kernel")
        pos = (struct.unpack_from("<i", self.data, 76)[0] - 1) * 1024
        n = int(struct.unpack_from("<d", self.data, pos + 16)[0])
        self.index = {}
        for j in range(n):
            target, origin, frame, code, first, last = struct.unpack_from(
                "<6i", self.data, pos + 40 + 40 * j
            )
            if (target, origin) in ((3, 0), (10, 0), (399, 3)):
                require((frame, code) == (1, 2), "Unexpected frame or interpolation")
                initial, span, size, num = struct.unpack_from("<4d", self.data, 8 * (last - 4))
                self.index[target] = (initial, span, int(size), int(num), first - 1)
        require(len(self.index) == 3, "Missing planetary centre")

    def component(self, body, t):
        initial, span, size, num, offset = self.index[body]
        j = int((t - initial) // span)
        require(0 <= j < num, "Outside the kernel's time range")
        row = struct.unpack_from(f"<{size}d", self.data, 8 * (offset + size * j))
        z = (t - row[0]) / row[1]
        require(abs(z) <= 1.0000001, "Bad epoch")
        degree = (size - 2) // 3
        basis = [1.0, z]
        for _ in range(2, degree):
            basis.append(2 * z * basis[-1] - basis[-2])
        return [sum(row[2 + k * degree + m] * c for m, c in enumerate(basis)) for k in range(3)]

    def l2(self, year):
        jd = 2451545.0 + (year - 2000.0) * 365.25
        t = (jd - 2451545.0 - (jd - 2443144.5003725) * 1.550519768e-8) * 86400
        bary, moon_offset, solar = (self.component(i, t) for i in (3, 399, 10))
        return [1.01 * (s - b - m) / 149597870.7 for s, b, m in zip(solar, bary, moon_offset)]


def direction(row, which, year, solar, parallax):
    a, b = (radians(float(row[which + "_" + key])) for key in ("ra", "dec"))
    x, y = (float(row[which + "_pm" + key]) * (year - 2016) / MAS for key in ("ra", "dec"))
    r = hypot(x, y)
    scale = sin(r) / r if r else 1.0
    # Transport the initial direction along a great circle. Add the parallax
    # vector before renormalizing, and use the chord to avoid arccos at small angles.
    plane = cos(r) * cos(b) - scale * y * sin(b)
    v = [
        plane * cos(a) - scale * x * sin(a),
        plane * sin(a) + scale * x * cos(a),
        cos(r) * sin(b) + scale * y * cos(b),
    ]
    u = [c + w * parallax / MAS for c, w in zip(v, solar)]
    return [c / hypot(*u) for c in u]


def compare(row, ephem):
    parallax = Decimal(row["ob_parallax"])
    lens = Decimal(row["lens_parallax"])
    if parallax.is_nan():
        vx, vy = (Decimal(row["ob_displacement_" + k + "_doubled"]) for k in ("ra", "dec"))
        require(vx == Decimal(row["ob_pmra"]) and vy == Decimal(row["ob_pmdec"]), "Motion encoding")
        category = "displacement" if vx or vy else "zero"
        parallax = Decimal(0)
        proxy = Decimal("4.74") * (vx * vx + vy * vy).sqrt() / 75
    else:
        category = "negative" if parallax < 0 else "nonnegative"
        proxy = max(parallax, Decimal(0))
    radius = Decimal(row["theta_e"])
    base = Decimal("2.854062733172987") ** 2 * Decimal(row["mass"])
    ref = base * (lens - parallax)
    alt = base * (lens - proxy)
    require(
        ref > 0 and alt <= ref and abs(ref.sqrt() / radius - 1) < Decimal("0.00000007"),
        "Radius reconstruction changed",
    )
    year = float(row["l2_tca"])
    orbit = ephem.l2(year)
    origin = direction(row, "lens", year, orbit, float(lens))

    def error(px):
        u = direction(row, "ob", year, orbit, float(px))
        angle = 2 * MAS * asin(hypot(*(x - y for x, y in zip(origin, u))) / 2)
        return abs(angle - float(row["l2_dist"]))

    old_err, new_err = error(parallax), error(proxy)
    require(new_err < 0.055, "Passage geometry differs")
    d = Decimal(row["l2_dist"])

    def shift(a):
        return ((d * d + 4 * a).sqrt() - d) / 2

    old = shift(ref)
    cut = Decimal("0.1")
    result = Counter(
        rows=1,
        changed=int(alt != ref),
        closer=int(new_err < old_err),
        reversed=int(alt <= 0),
        old_above=int(old >= cut),
    )
    if alt > 0:
        new = shift(alt)
        ratio = alt / ref
        require(
            ratio - Decimal("1e-26") <= new / old <= ratio.sqrt() + Decimal("1e-26"), "Ratio bound"
        )
        result.update(
            over_ten=int(new < Decimal(".9") * old),
            any_distance=int(ratio < Decimal(".81")),
            new_above=int(new >= cut),
            crossed=int(new < cut <= old),
        )
    return category, result, new_err, old_err


def listed():
    with TABLE.open(encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src)
        require(reader.fieldnames == ["scope", "group", *COUNTS], "Unexpected table")
        records = list(reader)
    require(len(records) == 8, "Group count")
    result = {(r["scope"], r["group"]): Counter({k: int(r[k]) for k in COUNTS}) for r in records}
    require(
        set(result) == {(scope, label) for scope in ("all", "window") for label in TYPES},
        "Wrong groups",
    )
    return result


def audit():
    data = listed()
    for label, expected in [
        ("all", (4842, 1625, 1610, 4, 263, 128, 4809, 4704, 101)),
        ("window", (75, 27, 26, 0, 2, 1, 75, 75, 0)),
    ]:
        total = Counter()
        for group in TYPES:
            record = data[label, group]
            require(
                0
                <= record["any_distance"]
                <= record["over_ten"]
                <= record["changed"]
                <= record["rows"],
                "Non-nested counts",
            )
            require(
                record["crossed"] + record["new_above"] + record["reversed"] == record["old_above"],
                "Nominal counts",
            )
            total.update(record)
        require(tuple(total[k] for k in COUNTS) == expected, "Aggregate discrepancy")
        print(
            f"{label}   {total['rows']} forecasts   {total['over_ten']} nominal shifts down over "
            f"10%   {total['any_distance']} at every positive separation"
        )


def reproduce(path, kernel):
    require(path.stat().st_size < 16 * 1024**2, "Expected a small table")
    rows = parse(path.read_bytes())
    ephem = Ephemeris(kernel)
    result = {(scope, k): Counter() for scope in ("all", "window") for k in TYPES}
    first, split = 2014.5624599, 2017.4041495
    end = 2000 + (2458869.417711 - 2451545.0) / 365.25
    before = after = within = intersects = 0
    best_edge = float("inf")
    lenses = set()
    age = Counter()
    more = 0
    worst = original = 0.0
    with localcontext() as c:
        c.prec = 40
        for row in rows:
            year = float(row["l2_tca"])
            dt = float(row["l2_err_tca"])
            require(Decimal(row["l2_shift_plus"]) >= Decimal(".1"), "Reported shift threshold")
            label, counts, new, old = compare(row, ephem)
            if counts["reversed"]:
                require(counts["old_above"], "Unordered pair changed classification")
            more += int(old - new > 0.01)
            best_edge = min(best_edge, abs(year - first), abs(year - end))
            age["before" if year < first else "after" if year > end else "in"] += 1
            original = max(original, old)
            worst = max(worst, new)
            result["all", label].update(counts)
            if first <= year <= end:
                lenses.add(row["lens_id"])
                before += int(year <= split)
                after += int(year > split)
                result["window", label].update(counts)
            within += int(first <= year - dt and year + dt <= end)
            intersects += int(year + dt >= first and year - dt <= end)
    require(
        more == 1537 and len(lenses) == 58 and 5.0 < best_edge * 365.25 * 1440 < 6.0,
        "Geometry check",
    )
    require(
        age == {"before": 90, "in": 75, "after": 4677} and round(original, 3) == 7.072,
        "Passage counts",
    )
    require((before, after, within, intersects) == (23, 52, 73, 76), "Time comparison")
    saved = listed()
    require(
        all(all(v[k] == saved[key][k] for k in COUNTS) for key, v in result.items()),
        "Group comparison",
    )
    print(
        f"Recomputed all eight groups and 4,842 trajectories. Maximum distance difference {worst:.6f} mas."
    )
    print(
        "23 earlier and 52 later peaks. Using the listed time errors, 73 intervals inside and 76 intersect."
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--url", action="store_true", help="Print the GAVO query URL without contacting it"
    )
    cli.add_argument("--table", type=Path)
    cli.add_argument("--kernel", type=Path)
    args = cli.parse_args()
    if args.url:
        print(URL)
    elif args.table and args.kernel:
        reproduce(args.table, args.kernel)
    elif args.table or args.kernel:
        cli.error("Supply both --table and --kernel")
    else:
        audit()
