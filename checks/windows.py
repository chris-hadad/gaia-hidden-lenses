"""Check nominal sample locations, relative CCD timing and Gaia's joint pairs."""

import csv
import hashlib
import math
from pathlib import Path
from statistics import median
from urllib.parse import urlencode

from gaia import BASE, PAIRS, read, require

TABLE = Path(__file__).resolve().parents[1] / "data/windows.csv"
DIGEST = "f1dcd9270551e833aec23d413785a855162de2f5b5d752fa65b42160e698a014"
# Separation in mas and position angle in degrees, secondary from primary.
# Entries from nss_resolved_pair, fixed independently of this calculation.
PAST = {
    "0834": (611.2168, 139.87822481576413, 1),
    "0996": (397.36642, 2.2593130113234183, -1),
}
INDICES = tuple(f"af{j}" for j in range(2, 10))
HEADER = ("event", "day", "obmt_rev", "scan_deg", "joint_mas", "timing_range", *INDICES)
FIELDS = (
    "source_id",
    "source_id_secondary",
    "solution_type",
    "separation",
    "position_angle",
)


def pair_url():
    ids = ",".join(s for pair in PAIRS.values() for s in pair)
    text = (
        f"SELECT {','.join(FIELDS)} FROM gaiadr4.nss_resolved_pair "
        f"WHERE source_id IN ({ids}) AND source_id_secondary IN ({ids})"
    )
    url = (
        BASE
        + "tap-server/tap/sync?"
        + urlencode(
            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable_plain", QUERY=text)
        )
    )
    return "pairs-nss.xml", url


def joint_check(directory):
    _, table = read(directory / pair_url()[0], True)
    meta = table.findall("{*}FIELD")
    types = {f.get("name"): f for f in meta}
    require(
        len(meta) == len(types) and set(FIELDS) <= types.keys(), "Joint pair schema"
    )
    require(
        types["source_id"].get("datatype")
        == types["source_id_secondary"].get("datatype")
        == "long"
        and types["separation"].get("unit") == "mas"
        and types["position_angle"].get("unit") == "deg",
        "Joint pair units or identities",
    )
    seen = set()
    for row in table.find("{*}DATA/{*}TABLEDATA"):
        v = dict(zip(types, (c.text for c in row), strict=True))
        ids = v["source_id"], v["source_id_secondary"]
        (key,) = [k for k, pair in PAIRS.items() if set(pair) == set(ids)]
        radius, angle, direction = PAST[key]
        require(
            ids == PAIRS[key][::direction]
            and key not in seen
            and v["solution_type"] == "ResolvedPairFixed",
            "Changed joint solution",
        )
        require(
            abs(float(v["separation"]) - radius) < 0.0001
            and abs(float(v["position_angle"]) - angle) < 0.000001,
            "Joint geometry changed",
        )
        seen.add(key)
    require(
        seen == PAIRS.keys() and int(table.get("nrows", 2)) == 2,
        "Incomplete joint pairs",
    )
    print("Both ResolvedPairFixed entries agree, including primary order.")


def joint_offset(key, angle):
    sep, pa, sign = PAST[key]
    return sign * sep * math.cos(math.radians(pa - angle))


def points(a, r, j):
    """Use the full nominal 12-bin AF2–9 interval, before profile fitting."""
    if r["n_samp_al"][j] == 0:
        return None
    flag = r["ccd_acq_flags"][j] & 0xFF
    if flag & 0xBC or not flag & 64 or r["gates"][j] or r["aocs_update"][j]:
        return None
    if set(r["shape_af"]) != {11} or a["ccd_proc_flags"][j] & 0x42F:
        return None
    values = r["af19_samples"][6 + 12 * (j - 2) : 6 + 12 * (j - 1)]
    c, error = a["centroid_pos_al"][j], a["centroid_pos_error_al"][j]
    p, step = r["sample_pos_al"][j], r["sample_size_al"][j]
    t = a["obs_time_tcb"][j]
    if not (
        t > 0
        and error > 0
        and abs(step - 58.9) < 0.1
        and all(math.isfinite(z) for z in (*values, c, p, error))
        and max(values) > min(values)
    ):
        return None
    return (c - p) / step, t, r["al_win_coord"][j]


def tangent(file):
    root, _ = read(file)
    return tuple(
        float(
            next(
                x.get("value")
                for x in root.iterfind(".//{*}PARAM")
                if x.get("name") == n
            )
        )
        for n in ("ra0", "dec0")
    )


def reconstruct(directory):
    from measure import calendar
    from profiles import profile_input

    for key in PAIRS:
        _, _, al, _, img, visits, _, _, use, phase, _, _ = calendar(directory, key)
        strict = {"early": [], "late": []}
        require(
            tangent(directory / f"{key}-al.xml")
            == tangent(directory / f"image-{key}.xml"),
            "Tangent points differ",
        )
        for t in use:
            a, r = al[t], img[t]
            require(
                a["g_class"] == r["g_class"] == 3
                and r["ccd_row"] == (t >> 12) & 7
                and len(r["af19_samples"]) == 102
                and len(r["shape_af"]) == 12,
                "Unexpected image",
            )
            require(
                tuple(r["n_samp_al"])
                == (20, 6, 12, 12, 12, 12, 12, 12, 12, 0 if r["ccd_row"] == 4 else 12),
                "Unexpected strip layout",
            )
            require(0 <= r["res_ref_time"] < 4096, "Bad acquisition clock")
            rev = ((t >> 17) * 204800 + r["res_ref_time"] * 50) / 21_600_000_000_000
            angle = next(
                a["scan_pos_angle"][j]
                for j in sorted(range(1, 10), key=lambda j: (abs(j - 4), j))
                if a["obs_time_tcb"][j] > 0 and math.isfinite(a["scan_pos_angle"][j])
            )
            columns = [points(a, r, j) for j in range(2, 10)]
            if phase[t] in strict:
                for j, point in enumerate(columns, 2):
                    if point is not None and profile_input(r, a, j) is not None:
                        strict[phase[t]].append(abs(point[0] - 5.5) > 6)
            valid = [v for v in columns if v is not None]
            span = None
            if len(valid) >= 2:
                # Pairwise differences, preserving integer ns until subtraction.
                span = max(
                    abs((x - y) - (tx - ty) / 982800 + (kx - ky))
                    for x, tx, kx in valid
                    for y, ty, ky in valid
                )
            yield (
                key,
                visits[t][0],
                rev,
                angle,
                joint_offset(key, angle),
                span,
                *(v[0] if v is not None else None for v in columns),
            )
        counts = [(sum(x), len(x)) for x in strict.values()]
        require(
            counts
            == ([(58, 89), (0, 617)] if key == "0834" else [(186, 291), (0, 471)]),
            "Stricter detector mask changed",
        )
        print(
            f"#{key} stricter image check, early {counts[0][0]}/{counts[0][1]} outside, late 0/{counts[1][1]}"
        )


def read_windows(visits, path=TABLE):
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST, "Changed window table"
    )
    with path.open(encoding="ascii", newline="") as handle:
        table = csv.DictReader(handle)
        require(tuple(table.fieldnames) == HEADER, "Changed columns")
        rows = list(table)
    for v, r in zip(visits, rows, strict=True):
        for k in HEADER[1:]:
            r[k] = float(r[k]) if r[k] else None
        require(
            v["event"] == r["event"] and abs(v["day"] - r["day"]) < 2.0e-8,
            "Window linkage",
        )
        require(
            abs(joint_offset(r["event"], r["scan_deg"]) - r["joint_mas"]) < 2.0e-7,
            "Pair projection",
        )
        require(
            (abs(v["separation"]) <= 95) == (abs(r["joint_mas"]) <= 95),
            "Near membership",
        )
    return rows


def audit(visits, windows):
    for key in PAIRS:
        pairs = [
            (v, w) for v, w in zip(visits, windows, strict=True) if v["event"] == key
        ]
        q = 10 ** (-0.4 * (0.20 if key == "0834" else 0.12))
        near = [
            (w["joint_mas"] * q / (1 + q), v["residual"])
            for v, w in pairs
            if v["phase"] == "late" and abs(w["joint_mas"]) <= 95
        ]
        error = median(abs(a - b) for a, b in near)
        require(
            all(a * b > 0 for a, b in near)
            and abs(error - (0.534618117 if key == "0834" else 0.464347868)) < 2.0e-6,
            "Joint solution check",
        )
        print(
            f"#{key} fixed pair, {len(near)} late close signs, median absolute error {error:.3f} mas"
        )
        for phase in ("early", "between", "late"):
            rows = [w for v, w in pairs if v["phase"] == phase]
            if not rows:
                continue
            values = [[w[k] for k in INDICES if w[k] is not None] for w in rows]
            outside = sum(abs(x - 5.5) > 6 for line in values for x in line)
            pad = sum(abs(x - 5.5) > 7 for line in values for x in line)
            total = sum(map(len, values))
            measured = sum(bool(v) for v in values)
            require(
                len(rows) - measured == (4 if key == "0834" and phase == "late" else 0),
                "Missing visit comparison",
            )
            span = [w["timing_range"] for w in rows if w["timing_range"] is not None]
            if phase == "early":
                require(
                    all(max(line) - min(line) > 28 for line in values),
                    "Early index span",
                )
                require(
                    all(any(abs(x - 5.5) > 7 for x in line) for line in values),
                    "Early visit exception",
                )
                require(
                    (outside, total, pad)
                    == ((61, 94, 58) if key == "0834" else (191, 299, 185))
                    and len(span) == len(rows)
                    and min(span) > 27.6,
                    "Early count or clock",
                )
            else:
                require(
                    outside == 0
                    and max(span) < 0.009
                    and total
                    == (8 if phase == "between" else 639 if key == "0834" else 484),
                    "Comparison",
                )
            print(
                f"  {phase}: {outside}/{total} outside, {pad} after padding, "
                f"{measured}/{len(rows)} visits compared, timing ranges {min(span):.5f} to {max(span):.5f} samples"
            )


def check_raw(directory, rows):
    for i, (got, expected) in enumerate(
        zip(reconstruct(directory), rows, strict=True), 1
    ):
        for k, x in zip(HEADER, got, strict=True):
            y = expected[k]
            if k == "event" or x is None or y is None:
                require(x == y, f"Window membership at row {i}, {k}")
            else:
                require(abs(x - y) < 2.0e-7, f"Window reproduction at row {i}, {k}")
    print("Every derived index, timing range and pair projection reproduced.")
