"""Reconstruct both parallax conventions from the public DR2 forecast. No downloads."""

import argparse
from collections import Counter
from decimal import Decimal as D, localcontext
import hashlib
import json
from math import asin, hypot
from pathlib import Path
from urllib.parse import urlencode
from xml.etree import ElementTree as ET

from forecast_counts import Ephemeris, MAS, direction, parse as read_later, require

FIELDS = (
    "event_id lens_id ob_id lens_ra lens_dec lens_pmra lens_pmdec lens_parallax "
    "lens_err_ra lens_err_dec lens_err_pmra lens_err_pmdec lens_err_parallax lens_phot_g_mean_mag "
    "ob_ra ob_dec ob_pmra ob_pmdec ob_parallax ob_err_ra ob_err_dec ob_err_pmra ob_err_pmdec "
    "ob_err_parallax ob_phot_g_mean_mag mass err_mass theta_e err_theta_e tca err_tca dist "
    "err_dist shift_plus err_shift_plus l2_tca l2_err_tca l2_dist l2_err_dist l2_shift_plus "
    "l2_err_shift_plus"
).split()
QUERY = "SELECT " + ",".join(FIELDS) + " FROM plc2.data ORDER BY event_id"
URL = "https://dc.g-vo.org/tap/sync?" + urlencode(
    dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable/td", MAXREC=5000, QUERY=QUERY)
)
SIGNATURE = "bd48187bb2516117f7c74f026a2ec5d5ecdd494c70315cce43b798cb7348f8c8"
UNIT = D(3600000)
K = D("2.854062733172987")
LIMIT = D(".029")


def parse(data):
    require(
        b"<!DOCTYPE" not in data.upper() and b"<!ENTITY" not in data.upper(), "Unexpected markup"
    )
    root = ET.fromstring(data)
    status = [
        x.get("value")
        for x in root.iterfind(".//{*}INFO")
        if x.get("name", "").upper() == "QUERY_STATUS"
    ]
    require(status and set(status) == {"OK"}, "TAP error or overflow")
    tabs = root.findall(".//{*}TABLE")
    require(len(tabs) == 1, "Expected one result")
    tab = tabs[0]
    cols = tab.findall("{*}FIELD")
    require([v.get("name") for v in cols] == FIELDS, "Expected the exact DR2 projection")
    for field, key in zip(cols, FIELDS, strict=True):
        if key.endswith("_id"):
            require(field.get("datatype") == ("char" if key == "event_id" else "long"), "Key type")
            continue
        if key.endswith(("pmra", "pmdec")):
            unit = "deg/yr"
        elif key.endswith(("_ra", "_dec", "parallax")):
            unit = "deg"
        elif key.endswith("tca"):
            unit = "yr"
        elif key.endswith("mass"):
            unit = "solMass"
        elif key.endswith("mag"):
            unit = "mag"
        else:
            unit = "mas"
        require(field.get("unit") == unit, "Check DR2 angular, year and mass units")
    cells = tab.find("{*}DATA/{*}TABLEDATA")
    require(
        cells is not None and len(cells) == 3914 and tab.get("nrows", "3914") == "3914",
        "Incomplete table",
    )
    rows = []
    for tr in cells:
        row = dict(zip(FIELDS, ((cell.text or "").strip() for cell in tr), strict=True))
        for key in ["ob_id", "lens_id"]:
            s = row[key]
            require(
                s.isdecimal() and 0 < int(s) < 2**63 and str(int(s)) == s, "Inexact endpoint ID"
            )
        rows.append(row)
    for key, n in [("event_id", 3914), ("lens_id", 2875), ("ob_id", 3882)]:
        require(len({r[key] for r in rows}) == n, "Key count")
    payload = (
        json.dumps(sorted(rows, key=lambda r: r["event_id"]), sort_keys=True, separators=(",", ":"))
        + "\n"
    )
    require(
        hashlib.sha256(payload.encode()).hexdigest() == SIGNATURE,
        "Different encoding or table version",
    )
    return rows


def conventions(raw):
    if raw.is_nan():
        return "missing", LIMIT, -LIMIT
    if raw < -LIMIT:
        return "below", LIMIT, D(0)
    return ("near" if raw < 0 else "nonnegative"), raw, raw


def test_row(row, kernel):
    row = row.copy()
    source = D(row["ob_parallax"]) * UNIT
    lens = D(row["lens_parallax"]) * UNIT
    for k in ["lens_pmra", "lens_pmdec", "ob_pmra", "ob_pmdec"]:
        mu = D(row[k])
        require(
            mu.is_nan() == (k.startswith("ob_") and source.is_nan()), "Position-only convention"
        )
        row[k] = 0.0 if mu.is_nan() else float(mu * UNIT)
    label, scale, geometry = conventions(source)
    a = K * K * D(row["mass"])
    radius = D(row["theta_e"])
    original, changed = a * (lens - scale), a * (lens - geometry)
    require(
        0 < original <= changed and abs(original.sqrt() / radius - 1) < D("1e-7"), "Radius mismatch"
    )
    inferred = lens - radius**2 / a
    require(abs(inferred - scale) < D("0.000047"), "Inverted source parallax")
    result = Counter(rows=1)
    for prefix, name in [("", "earth"), ("l2_", "l2")]:
        date = float(row[prefix + "tca"])
        base = kernel.l2(date)
        if not prefix:
            base = [x / 1.01 for x in base]
        # The shared great-circle function subtracts 2016. Set its time argument
        # to replicate years since J2015.5. The observer stays at the listed date.
        centre = direction(row, "lens", date + 0.5, base, float(lens))
        distance = D(row[prefix + "dist"])

        def error(q):
            target = direction(row, "ob", date + 0.5, base, float(q))
            sep = 2 * MAS * asin(hypot(*(u - v for u, v in zip(centre, target))) * 0.5)
            return abs(sep - float(distance))

        first = error(scale)
        second = error(geometry)
        require(second < 0.048, "Separation differs")

        def shift(area):
            return ((distance * distance + 4 * area).sqrt() - distance) / 2

        h = shift(original)
        alt = shift(changed)
        require(
            abs(shift(radius**2) / D(row[prefix + "shift_plus"]) - 1) < D("2e-7"),
            "Nominal image shift",
        )
        require(alt >= h >= D(".1"), "Nominal threshold")
        result[name + "_closer"] = int(second < first)
        result[name + "_better"] = int(second + 0.01 < first)
        result[name + "_worse"] = int(second > first + 0.01)
        result[name + "_increase"] = int(alt > h * D("1.01"))
    return label, result


def audit():
    for text, expected in [
        ("NaN", ("missing", ".029", "-.029")),
        ("-.045", ("below", ".029", "0")),
        ("-.018", ("near", "-.018", "-.018")),
        (".2", ("nonnegative", ".2", ".2")),
    ]:
        require(conventions(D(text)) == (expected[0], D(expected[1]), D(expected[2])), "Convention")
    print("DR2 scale and geometry rules checked on four example inputs.")


def compute(table, kernel, later=None):
    require(table.stat().st_size < 16 << 20, "Expected a small table")
    rows = parse(table.read_bytes())
    ephem = Ephemeris(kernel)
    result = {}
    with localcontext() as ctx:
        ctx.prec = 40
        for r in rows:
            group, counts = test_row(r, ephem)
            result.setdefault(group, Counter()).update(counts)
    for group in ["missing", "below", "near", "nonnegative"]:
        print(group, dict(result[group]))
    combined = sum(result.values(), Counter())
    require(
        combined
        == Counter(
            rows=3914,
            earth_closer=1726,
            earth_better=1541,
            earth_worse=8,
            l2_closer=1727,
            l2_better=1548,
            l2_worse=8,
            earth_increase=62,
            l2_increase=62,
        ),
        "DR2 total differs",
    )
    require(
        [result[k]["rows"] for k in ("missing", "below", "near", "nonnegative")]
        == [1060, 703, 48, 2103],
        "DR2 strata differ",
    )
    print(
        "Verified 3,914 radii and both observer positions. 62 shifts up over 1% at each observer."
    )
    if later is not None:
        require(later.stat().st_size < 16 << 20, "Expected a small later table")

        def pairs(x):
            return {(r["lens_id"], r["ob_id"]) for r in x}

        common = pairs(rows) & pairs(read_later(later.read_bytes()))
        require(len(common) == 2555, "Key intersection differs")
        print("2,555 ordered ID pairs recur. A shared identifier does not prove identity.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--url", action="store_true")
    for k in ["table", "kernel", "later"]:
        p.add_argument("--" + k, type=Path)
    args = p.parse_args()
    if args.url:
        print(URL)
    elif args.table and args.kernel:
        compute(args.table, args.kernel, args.later)
    elif any([args.later, args.table, args.kernel]):
        p.error("Supply --table and --kernel together.")
    else:
        audit()
