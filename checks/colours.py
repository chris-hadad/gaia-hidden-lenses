"""Test the necessity of a common flux plane. Standard library, offline.

With --raw and --calibration, use the two original stars and the public CU5
tables. The calculation uses raw flux intervals in all three bands.
See COLOUR.md for the scope of this diagnostic.
"""

import argparse
from bisect import bisect
import csv
from fractions import Fraction as Q
import hashlib
import io
import math
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import gaia
from gaia import require
from strips import duplicates, era, VERSIONS

CALIBRATION = "5f77c4e58643d855f63cd8d1894b8c5bfc169fa9c2eafd85fc6308885cb1fd3f"
PHOT_VERSION = "4545785689505005589"
BANDS = ("g", "bp", "rp")
TABLE = Path(__file__).resolve().parents[1] / "data/colour.csv"
CUTS = ("complete", "primary", "mean_flags", "strict")
DIGEST = "851c5b93ea11df39ddd6a608bed17875c12938d75e5aba5ed9bc2bdefc8fbd3f"


def corrections(path):
    require(
        path.is_file() and not path.is_symlink() and path.stat().st_size < 1 << 20, "Calibration path"
    )
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == CALIBRATION, "Expected the original DR4 calibration zip")
    out = {}
    with ZipFile(io.BytesIO(raw)) as archive:
        for band, suffix, n in zip(BANDS, ("Gfov", "Bp", "Rp"), (36, 40, 39)):
            (name,) = [
                name
                for name in archive.namelist()
                if name.endswith("/AdditionalErrors" + suffix + ".csv")
            ]
            entries = csv.DictReader(io.StringIO(archive.read(name).decode("utf-8-sig")))
            pairs = [
                (float(r[suffix.lower() + "_mag"]), float(r["AdditionalFluxError"])) for r in entries
            ]
            require(len(pairs) == n and all(a[0] < b[0] for a, b in zip(pairs, pairs[1:])), "CU5 bins")
            out[band] = list(zip(*pairs))
    return out


def additional(table, mag):
    x, y = table
    i = bisect(x, mag)
    if i == 0:
        return y[0]
    if i == len(x):
        return y[-1]
    return y[i - 1] + (mag - x[i - 1]) * (y[i] - y[i - 1]) / (x[i] - x[i - 1])


def finite(*items):
    return all(x is not None and math.isfinite(x) for x in items)


def valid(a):
    flags, status = a["transit_acq_flags"], a["transit_proc_flags"]
    return (
        isinstance(flags, int)
        and isinstance(status, int)
        and 8192 <= flags < 16384
        and flags & 96 in (32, 64)
        and not status & 0x8000
        and status & 112 in (16, 32, 48)
        and status & 15 <= 5
    )


def normal_day(a):
    bc = a["obs_time_bary_corr"]
    if not valid(a) or not finite(bc, a["parallax_factor_al"], a["parallax_factor_ac"]):
        return None
    t = []
    for j in range(1, 10):
        ns = a["obs_time_tcb"][j]
        err = a["centroid_pos_error_al"][j]
        if (
            isinstance(ns, int)
            and ns > 0
            and not a["ccd_proc_flags"][j] & 0x42F
            and finite(a["scan_pos_angle"][j], a["centroid_pos_al"][j], err)
            and err > 0
        ):
            day, rest = divmod(ns, 86400000000000)
            t.append((day + (rest + bc) / 86400000000000, 1 / err**2))
    if len(t) < 5:
        return None
    return math.fsum(time * w for time, w in t) / math.fsum(w for _, w in t)


def rate(p, table):
    if p is None or not p["g_n_obs"] or not 1 <= p["g_n_obs"] <= 9:
        return None
    row = []
    for b in BANDS:
        day, y, e, mag = [p[b + "_" + field] for field in ("obs_time", "flux", "flux_error", "mag")]
        if not finite(day, y, e, mag) or min(y, e) <= 0:
            return None
        row.append((Q(y), Q(math.hypot(e, additional(table[b], mag)))))
    return row


def passes(a, p):
    info = p["xp_ccd_info_flags"]
    flags = p["phot_ccd_proc_flags"]
    if (
        not info
        or not flags
        or len(info) != 2
        or len(flags) != 12
        or any(info)
        or not all(0 <= x < 32768 for x in flags)
        or not valid(p)
        or p["transit_acq_flags"] & 15
        or any(x & 0x212A for x in flags[10:])
        or a["multipeak"] is not False
        or a["blended"] is not False
        or (a["transit_proc_flags"] | p["transit_proc_flags"]) & 0x480
    ):
        return ()
    keep = ["primary"]
    if not any(x & 192 for x in flags[10:]):
        keep.append("mean_flags")
    if (
        not any(x & (1 | 4 | 16 | 64 | 128 | 16384) for x in flags[1:])
        and all(r["transit_proc_flags"] & 15 not in (1, 2, 3) for r in (a, p))
        and sum(x is True for x in a["used_by_agis_al"][1:]) >= 5
    ):
        keep.append("strict")
    return keep


def timed(rows, missing):
    order = sorted((day, tid) for tid, day in rows if tid not in missing and finite(day))
    return {tid for (a, i), (b, j) in zip(order, order[1:]) if (b - a) * 86400 <= 60 for tid in (i, j)}


def readings(directory, key, table):
    sid = gaia.PAIRS[key][0]
    al = gaia.read_product(directory / (key + "-al.xml"), sid, "al", version=VERSIONS["al"])
    path = directory / (key + "-g.xml")
    _, tab = gaia.read(path)
    units = {n.get("name"): n.get("unit") for n in tab.findall("{*}FIELD")}
    for b in BANDS:
        for field, u in [
            ("mag", "mag"),
            ("obs_time", "d"),
            ("flux", "'electron'.s**-1"),
            ("flux_error", "'electron'.s**-1"),
        ]:
            require(units[b + "_" + field] == u, "Band units")
    photo = gaia.read_product(path, sid, "g", version=PHOT_VERSION)
    require(
        photo.keys() <= al.keys() and len(al) == {"0834": 105, "0996": 126}[key],
        "Unexpected star calendar",
    )
    omitted = duplicates(al, set(photo))
    dates = {k: normal_day(a) for k, a in al.items()}
    extra = timed(dates.items(), omitted)
    for b in BANDS:
        extra.update(timed(((k, p[b + "_obs_time"]) for k, p in photo.items()), omitted))
    counters = {m: [] for m in CUTS}
    used = peaks = warnings = 0
    for k, a in al.items():
        if k in omitted or k in extra or era(k, None) != "late" or dates[k] is None:
            continue
        used += 1
        p = photo.get(k)
        triple = rate(p, table)
        if triple is None:
            continue
        dt = tuple((p[b + "_obs_time"] - p["g_obs_time"]) * 86400 for b in ("bp", "rp"))
        masked = a["multipeak"] is not False or a["blended"] is not False
        warning = bool((a["transit_proc_flags"] | p["transit_proc_flags"]) & 0x480)
        if masked:
            peaks += 1
        elif warning:
            warnings += 1
        for m in ("complete", *passes(a, p)):
            counters[m].append((triple, dt, k, p["phot_ccd_proc_flags"][10:]))
    require(
        (used, peaks, warnings) == {"0834": (86, 25, 0), "0996": (63, 30, 16)}[key],
        "Position counts and cuts",
    )
    return counters


def clip(poly, a, b, rhs):
    """Intersect a closed convex polygon with a*x + b*y <= rhs, including lines and points."""
    pts = []
    for i, (x, y) in enumerate(poly):
        u, v = poly[i - 1]
        here = a * x + b * y - rhs
        previous = a * u + b * v - rhs
        if here * previous < 0:
            w = previous / (previous - here)
            pts.append((u + w * (x - u), v + w * (y - v)))
        if here <= 0:
            pts.append((x, y))
    return pts


def feasible(rows, t):
    """Can one plane through zero intersect all these nonnegative three-rate boxes?"""
    require(t >= 0, "Negative tolerance")
    # One sign against two. The normal has sum of absolute values one.
    # A normal with no opposed signs forces at least one rate to be zero throughout.
    for j in range(3):
        k, lane = (j + 1) % 3, (j + 2) % 3
        poly = [(Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(1))]
        for r in rows:
            lo = [max(Q(0), v - e * t) for v, e in r]
            hi = [v + e * t for v, e in r]
            poly = clip(poly, -lo[j] - hi[k], -lo[j] - hi[lane], -lo[j])
            poly = clip(poly, hi[j] + lo[k], hi[j] + lo[lane], hi[j])
            if not poly:
                break
        if poly:
            return True
    return False


def minimum(rows):
    """Smallest passing integer number of thousandths. The previous step must fail."""
    if feasible(rows, Q(0)):
        return 0
    a, b = 0, 1000
    while not feasible(rows, Q(b, 1000)):
        b *= 2
        require(b < 10**9, "Tolerance not bracketed")
    while b - a > 1:
        mid = (a + b) // 2
        if feasible(rows, Q(mid, 1000)):
            b = mid
        else:
            a = mid
    return b


def check_single(key, visits, index):
    # Explain the influential visit without treating it as an identified physical event.
    rates, times, tid, flags = visits[index]
    require(0 < times[0] < times[1], "Individual measurement order")
    g, bp, rp = [row[0] / median(v[0][j][0] for v in visits) for j, row in enumerate(rates)]
    require(abs(g - 1) <= Q(1, 10), "G near median")
    if key == "0834":
        require(min(bp, rp) > 5 and all(x & 64 for x in flags), "Two large flagged rates")
    else:
        require(abs(bp - 1) <= Q(1, 10) and rp > 2 and flags[1] & 128, "Large flagged red rate")
    return tid


def recompute(directory, table):
    out = []
    for key in gaia.PAIRS:
        records = readings(directory, key, table)
        identities = set()
        for mask, visits in records.items():
            row = dict(
                event=key, mask=mask, visits=len(visits), millisteps="", deletions="", bp_s="", rp_s=""
            )
            if visits:
                values = [item[0] for item in visits]
                price = minimum(values)
                require((price <= 6000) == feasible(values, 6), "Tolerance mismatch")
                row["millisteps"] = price
                if price > 6000:
                    single = [j for j in range(len(values)) if feasible(values[:j] + values[j + 1 :], 6)]
                    row["deletions"] = len(single)
                    require(len(single) == 1, "Unexpected deletion count")
                    identities.add(check_single(key, visits, single[0]))
                for j, b in enumerate(("bp", "rp")):
                    row[b + "_s"] = f"{median(item[1][j] for item in visits):.3f}"
            out.append(row)
        require(len(identities) == 1, "Influential visit changed within a star")
    print("Single-visit effects, band ratios and source-mean flags reproduced.")
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(out[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(out)
    return buf.getvalue().encode("ascii")


def audit():
    raw = TABLE.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == DIGEST, "Changed three-rate results")
    rows = list(csv.DictReader(io.StringIO(raw.decode("ascii"))))
    require(
        [(r["event"], r["mask"]) for r in rows] == [(k, m) for k in gaia.PAIRS for m in CUTS],
        "Incomplete comparisons",
    )
    require([int(r["visits"]) for r in rows] == [80, 55, 10, 9, 46, 0, 0, 0], "Missing visits")
    for r in rows:
        if not int(r["visits"]):
            require(
                all(not r[k] for k in ("millisteps", "deletions", "bp_s", "rp_s")), "Empty selection"
            )
        else:
            fail = int(r["millisteps"]) > 6000
            require((r["deletions"] == "1") if fail else (r["deletions"] == ""), "Deletion checks")
            require(0 < float(r["bp_s"]) < float(r["rp_s"]) < 60, "Band timing")
        price = int(r["millisteps"]) / 1000 if r["millisteps"] else None
        limit = "no test" if price is None else f"first passing multiplier {price:.3f}"
        print(f"#{r['event']} {r['mask']} {r['visits']} visits, {limit}")
    return raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--calibration", type=Path)
    args = parser.parse_args()
    if bool(args.raw) != bool(args.calibration):
        parser.error("Give both --raw and --calibration for a raw replay")
    frozen = audit()
    if args.raw:
        require(recompute(args.raw, corrections(args.calibration)) == frozen, "Different DR4 result")
        print("Three-rate table reproduced from all four stellar files and the CU5 coefficients.")
