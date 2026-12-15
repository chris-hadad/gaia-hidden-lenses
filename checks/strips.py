"""Compare Gaia's image grid with fitted positions, one transit at a time.

For the optional archive replay, G supplies only integer transit IDs.
This code never estimates a stellar position from the clock.
"""

import argparse
from collections import defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
import io
import math
from pathlib import Path
import re
from statistics import median

import gaia
from gaia import require
import windows

DATA = Path(__file__).resolve().parents[1] / "data"

VERSIONS = {"al": "2888461026632663040", "image": "24020608545901"}
KEY_VERSIONS = {
    "4545785689505005588",
    "4545785689505005589",
    "4545785689505005591",
    "4545785689505005592",
}
TDI = 982800
PITCH = 4940 * 59.9641857803 / 59.9605
PERIODS = ("early", "original", "overlap", "transition", "ordinary", "cleaning", "late")
# Thresholds in milli-revolutions. One revolution is 21,600 seconds on board.
CUTS = (1166000, 1189300, 1190000, 1192100, 1316490, 1389113)
ORIGINAL = ("original", "overlap")
CHANGE = ("overlap", "transition")
CLOCKS = {"0834": (1700.40519, 23.47656), "0996": (1704.83824, 28.45944)}


def era(tid, im):
    ticks = 4096 * ((tid >> 17) & (2**42 - 1))
    if im is not None:
        remainder = im["res_ref_time"]
        require(0 <= remainder < 4096, "Invalid acquisition time")
        ticks += remainder
    return PERIODS[sum(50 * ticks >= 21_600_000_000 * edge for edge in CUTS)]


def supplied(folder, label, sid):
    paths = {
        "al": folder / (label + "-al.xml"),
        "image": folder / ("image-" + label + ".xml"),
        "g": folder / (label + "-g.xml"),
    }
    al, images = [gaia.read_product(paths[k], sid, k, version=v) for k, v in VERSIONS.items()]
    root, _ = gaia.read(paths["g"])
    (version,) = [
        f.get("value") for f in root.iterfind(".//{*}PARAM") if f.get("name") == "solution_id"
    ]
    require(version in KEY_VERSIONS, "Unverified photometry version")
    g = gaia.read_product(paths["g"], sid, "g", version=version, keys_only=True)
    require(
        windows.tangent(paths["al"]) == windows.tangent(paths["image"]), "Different reference points"
    )
    for t in images:
        r = images[t]
        require(
            r["ccd_row"] == ((t >> 12) & 7) and r["g_class"] in (0, 1, 2, 3), "Bad CCD row or class"
        )
        if t in al:
            require(r["g_class"] == al[t]["g_class"], "Window class disagreement")
        if r["g_class"] == 3:
            n = 0 if r["ccd_row"] == 4 else 12
            require(
                r["n_samp_al"] == (20, 6, 12, 12, 12, 12, 12, 12, 12, n)
                and len(r["af19_samples"]) == 102
                and len(r["shape_af"]) == 12,
                "Unexpected faint strip",
            )
    return al, images, set(g)


def duplicates(al, g):
    seen = sorted(set(al) | g)
    return {
        k
        for u, v in zip(seen, seen[1:])
        if ((v >> 17) - (u >> 17)) * 204800 <= 60_000_000_000
        for k in (u, v)
    }


def epoch(r):
    if not all(
        r[k] is not None and math.isfinite(r[k])
        for k in ("obs_time_bary_corr", "parallax_factor_al", "parallax_factor_ac")
    ):
        return None
    for j in (4, 3, 5, 2, 6, 1, 7, 8, 9):
        t = r["obs_time_tcb"][j]
        if t > 0 and math.isfinite(r["scan_pos_angle"][j]):
            days, ns = divmod(t, 86_400_000_000_000)
            return days + (ns + r["obs_time_bary_corr"]) / 86_400_000_000_000
    return None


def available(t, al, images, repeated):
    return (
        t in al
        and t in images
        and t not in repeated
        and images[t]["g_class"] == 3
        and epoch(al[t]) is not None
    )


def gap(im, j=2, k=8):
    def coordinate(a):
        return im["al_win_coord"][a] - im["sample_pos_al"][a] / im["sample_size_al"][a]

    return coordinate(k) - coordinate(j)


def cell(tid):
    fov, row = 1 + ((tid >> 15) & 3), (tid >> 12) & 7
    require(fov in (1, 2) and 1 <= row <= 7, "Unknown pointing")
    return fov, row


def timed(point):
    i, t, c = point
    return Fraction(i) + c - Fraction(t, TDI)


def contrast(a, b, c):
    """Middle residual after fitting a clock offset and slope from the two ends."""
    t0, t1, t2 = a[1], b[1], c[1]
    require(t0 < t1 < t2, "Clock order")
    # Work with differences from the nominal TDI clock before interpolation.
    return float(((t2 - t1) * (timed(b) - timed(a)) + (t1 - t0) * (timed(b) - timed(c))) / (t2 - t0))


def maximum(r, j):
    u = r["af19_samples"][6 + 12 * (j - 2) : 6 + 12 * (j - 1)]
    i = u.index(max(u))
    if i == 0 or i == 11:
        return i
    slope = (u[i + 1] - u[i - 1]) * 0.5
    curvature = u[i + 1] + u[i - 1] - 2 * u[i]
    return i - slope / curvature if curvature < 0 else i


def af1(a, r):
    x = r["af19_samples"][:6]
    if (
        r["gates"][1]
        or r["ccd_acq_flags"][1] & 0xFC
        or r["aocs_update"][1]
        or a["ccd_proc_flags"][1] & 0x42F
        or a["obs_time_tcb"][1] <= 0
        or not all(math.isfinite(y) for y in x)
        or max(x) == min(x)
    ):
        return None
    p, d = r["sample_pos_al"][1], r["sample_size_al"][1]
    w, e = a["centroid_pos_al"][1], a["centroid_pos_error_al"][1]
    if abs(d - 58.9) < 0.1 and e > 0 and all(map(math.isfinite, (p, w, e))):
        return ((w - p) / d, a["obs_time_tcb"][1], r["al_win_coord"][1])
    return None


def earlier_examples(folder):
    """Learn detector differences from the previously published late visits only."""
    by_detector = defaultdict(list)
    counts = defaultdict(int)
    for key, (t0, duration) in CLOCKS.items():
        al, im, g = supplied(folder, key, gaia.PAIRS[key][0])
        repeated = duplicates(al, g)
        for t in sorted(al):
            if not available(t, al, im, repeated):
                continue
            u = abs(epoch(al[t]) - t0) / duration
            a, r = al[t], im[t]
            x, y = (windows.points(a, r, j) for j in (2, 8))
            if not x or not y:
                continue
            d = float(timed(x) - timed(y))
            if u <= 2:
                counts["early"] += 1
                require(x[0] > 12.5 and y[0] < -1.5 and d > 20, "Early comparison changed")
            if u > 3:
                counts["late"] += 1
                by_detector[cell(t)].append(gap(r))
                require(abs(d) < 0.005, "Late comparison changed")
    require(counts == {"early": 50, "late": 141} and len(by_detector) == 14, "Missing reference rows")
    return {k: (len(v), median(v) - 6 * PITCH) for k, v in sorted(by_detector.items())}


def compare(a, r, prediction):
    x = windows.points(a, r, 2)
    y = windows.points(a, r, 8)
    if not x or not y:
        return None
    d = float(timed(x) - timed(y))
    e = gap(r) / 6
    peak = x[0] - y[0] + maximum(r, 8) - maximum(r, 2)
    result = dict(
        d=d,
        e=e,
        i2=x[0],
        i8=y[0],
        free=peak,
        error=d - prediction,
        large=x[0] > 12.5 and y[0] < -1.5 and d > 20,
        stable=max(abs(x[0] - 5.5), abs(y[0] - 5.5)) <= 6 and abs(d) < 0.05,
        unblended=a["blended"] is False,
        single=a["blended"] is False and a["multipeak"] is False,
        used=any(t is True for t in a["used_by_agis_al"][1:]),
        strong=abs(d - prediction) < 1 and abs(e - PITCH) < 0.1 and peak > 20,
        ungated=not a["gates"][2] and not a["gates"][8],
        clear=not any(a["gates"][2:9]),
    )
    first = af1(a, r)
    last = windows.points(a, r, 9)
    if first and result["ungated"] and not a["gates"][1]:
        result["start"] = contrast(first, x, y)
    if last and result["ungated"] and not a["gates"][9]:
        result["end"] = contrast(x, y, last)
        result["peak_end"] = contrast(
            *[(maximum(r, j), w[1], w[2]) for j, w in ((2, x), (8, y), (9, last))]
        )
    scale = math.hypot(r["sample_size_ac"][0], r["shear_term_al"][0]) / 12
    if 58 < scale < 60 and a["zeta"] is not None and math.isfinite(a["zeta"]):
        velocity = (r["sample_size_al"][8] + r["sample_size_al"][2]) / 2
        shift = (y[2] - x[2]) * velocity + r["sample_pos_al"][2] - r["sample_pos_al"][8]
        result["q"] = shift / (6 * scale * math.cos(math.radians(a["zeta"])))
    return result


def strips(im):
    """Usable *image* steps include visits with no fitted positions."""
    if im is None or im["g_class"] != 3 or set(im["shape_af"]) != {11}:
        return {}
    useful = set()
    for j in range(2, 9):
        bins = im["af19_samples"][6 + 12 * (j - 2) : 6 + 12 * (j - 1)]
        if (
            im["n_samp_al"][j] == 12
            and im["ccd_acq_flags"][j] & 0xFC == 64
            and not im["aocs_update"][j]
            and not im["gates"][j]
            and abs(im["sample_size_al"][j] - 58.9) < 0.1
            and math.isfinite(im["sample_pos_al"][j])
            and all(map(math.isfinite, bins))
            and max(bins) > min(bins)
        ):
            useful.add(j)
    steps = {j: gap(im, j, j + 1) for j in range(2, 8) if {j, j + 1} <= useful}
    if {2, 8} <= useful:
        steps["mean"] = gap(im) / 6
    return steps


def collect(al, images, g, predictions):
    repeated = duplicates(al, g)
    by_time = {k: [] for k in PERIODS}
    for t in sorted(set(al) | set(images) | g):
        period = era(t, images.get(t))
        row = None
        if available(t, al, images, repeated):
            row = compare(al[t], images[t], predictions[cell(t)][1])
        ac = al[t]["ac_rate"] if t in al else None
        rate = (
            "unknown"
            if ac is None or not math.isfinite(ac)
            else ("fast" if abs(ac) >= 0.15 else "slow")
        )
        by_time[period].append((row, strips(images.get(t)), rate))
    return by_time


def tabulate(code, series):
    for when in PERIODS:
        records = series[when]
        good = [x for x, _, _ in records if x]
        clean = [x for x in good if x["ungated"]]
        hot = [x for x, _, speed in records if x and speed == "fast"]
        image_pairs = [g["mean"] for _, g, _ in records if "mean" in g]
        full = [
            (x, {j: g[j] for j in range(2, 8)})
            for x, g, _ in records
            if all(j in g for j in range(2, 8))
        ]
        both = [(x, g) for x, g in full if x and x["clear"]]

        def regular(g):
            return all(abs(v - PITCH) < 0.1 for v in g.values())

        def wide(g):
            return all(v > 4943 for v in g.values())

        first = [x for x in clean if "start" in x]
        last = [x for x in clean if "end" in x]
        result = dict(
            star=code,
            period=when,
            offered=len(records),
            compared=len(good),
            large=sum(x["large"] for x in good),
            stable=sum(x["stable"] for x in good),
            regular=sum(abs(x["e"] - PITCH) < 0.1 for x in good),
            wide=sum(x["e"] > 4943 for x in good),
            clock_free=sum(x["free"] > 20 for x in good),
            predicted=sum(x["strong"] for x in good),
            within_02=sum(abs(x["error"]) * 58.93 <= 0.2 for x in good),
            images=len(image_pairs),
            images_regular=sum(abs(z - PITCH) < 0.1 for z in image_pairs),
            images_wide=sum(z > 4943 for z in image_pairs),
            unblended=sum(x["unblended"] for x in good),
            unblended_large=sum(x["large"] for x in good if x["unblended"]),
            single=sum(x["single"] for x in good),
            single_large=sum(x["large"] for x in good if x["single"]),
            agis=sum(x["used"] for x in good),
            ungated=len(clean),
            ungated_large=sum(x["large"] for x in clean),
            ungated_stable=sum(x["stable"] for x in clean),
            start=len(first),
            start_high=sum(x["start"] > 2 for x in first),
            start_small=sum(abs(x["start"]) < 0.05 for x in first),
            end=len(last),
            end_low=sum(x["end"] < -1.5 for x in last),
            end_small=sum(abs(x["end"]) < 0.05 for x in last),
            end_peak=sum(abs(x["peak_end"]) < 1 for x in last),
            scaled=sum("q" in x for x in good),
            near_4940=sum(abs(x["q"] - 4940) < 0.1 for x in good if "q" in x),
            fast_offers=sum(rate == "fast" for _, _, rate in records),
            fast=len(hot),
            fast_large=sum(x["large"] for x in hot),
            fast_ungated=sum(x["ungated"] for x in hot),
            fast_ungated_large=sum(x["large"] for x in hot if x["ungated"]),
            six=len(full),
            six_regular=sum(regular(g) for _, g in full),
            six_wide=sum(wide(g) for _, g in full),
            joint=len(both),
            joint_regular=sum(regular(g) and x["large"] and x["strong"] for x, g in both),
            joint_wide=sum(wide(g) and x["stable"] for x, g in both),
        )
        yield result


def adjacent_table(code, series):
    for when in PERIODS:
        for j in range(2, 8):
            values = [v[j] for _, v, _ in series[when] if j in v]
            yield dict(
                star=code,
                period=when,
                first=j,
                second=j + 1,
                available=len(values),
                regular=sum(abs(x - PITCH) < 0.1 for x in values),
                wide=sum(x > 4943 for x in values),
            )


def encoded(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode("ascii")


def measure(folder, controls):
    from affine import clocks
    from static_fit import proof

    forecasts = earlier_examples(folder)
    table = []
    steps = []
    for code, sid in controls.items():
        series = collect(*supplied(folder, code, sid), forecasts)
        table.extend(tabulate(code, series))
        steps.extend(adjacent_table(code, series))
    return {
        "affine.csv": encoded(list(clocks(folder))),
        "static_fit.csv": encoded(list(proof(folder))),
        "strips.csv": encoded(table),
        "steps.csv": encoded(steps),
        "forecast.csv": encoded(
            [
                dict(telescope=f, row=r, late=n, prediction=f"{p:.7f}")
                for (f, r), (n, p) in forecasts.items()
            ]
        ),
    }


def controls_table(rows):
    result = {}
    for row in rows:
        code, sid = row["star"], row["source_id"]
        require(re.fullmatch("[NS][PMCAV][12]", code) and code not in result, "Unexpected star label")
        require(
            sid.isascii()
            and sid.isdecimal()
            and sid == str(int(sid))
            and 0 < int(sid) < 2**63
            and sid not in result.values(),
            "Invalid catalogue identity",
        )
        require(
            row["sample"] == ("primary" if code[1] in "PMC" else "additional")
            and row["draw"] == ("position" if code[-1] == "1" else "isolated")
            and row["isolated"] in ("0", "1")
            and (code[-1] != "2" or row["isolated"] == "1"),
            "Changed field or draw",
        )
        result[code] = sid
    return result


def archive_urls(controls):
    for code, sid in controls.items():
        require(
            re.fullmatch("[NS][PMCAV][12]", code) and re.fullmatch("[0-9]{1,19}", sid),
            "Invalid request",
        )
        for key, product in (("al", "ASTROMETRY"), ("image", "IMAGE"), ("g", "PHOTOMETRY")):
            name = ("image-" + code if key == "image" else code + "-" + key) + ".xml"
            yield (
                name,
                (
                    gaia.BASE
                    + "data-server/data?RETRIEVAL_TYPE=EPOCH_"
                    + product
                    + "&ID="
                    + sid
                    + "&RELEASE=Gaia+DR4&FORMAT=VOTABLE"
                ),
            )


def parsed(data):
    return list(csv.DictReader(io.StringIO(data.decode("ascii"))))


def load_tables():
    """Verify the exact public ID list and tables before any optional requests."""
    from strip_hashes import DIGESTS

    require(
        set(DIGESTS)
        == {"affine.csv", "static_fit.csv", "controls.csv", "strips.csv", "steps.csv", "forecast.csv"},
        "Inventory",
    )
    raw = {}
    for name, digest in DIGESTS.items():
        data = (DATA / name).read_bytes()
        require(sha256(data).hexdigest() == digest, "Changed " + name)
        raw[name] = data
    return raw


def read_counts(data, controls):
    numeric = {}
    for row in parsed(data):
        k = row.pop("star"), row.pop("period")
        require(k not in numeric and all(v.isdecimal() for v in row.values()), "Invalid count")
        r = {k: int(v) for k, v in row.items()}
        require(
            r["large"] + r["stable"] <= r["compared"] <= r["offered"]
            and r["joint_regular"] + r["joint_wide"] <= r["joint"] <= r["six"] <= r["offered"]
            and r["fast_ungated_large"]
            <= r["fast_ungated"]
            <= r["fast"]
            <= r["fast_offers"]
            <= r["offered"]
            and r["ungated"] <= r["compared"]
            and r["single"] <= r["unblended"] <= r["compared"]
            and r["scaled"] <= r["compared"]
            and r["near_4940"] <= r["scaled"],
            "Broken denominator",
        )
        numeric[k] = r
    require(numeric.keys() == {(k, p) for k in controls for p in PERIODS}, "Missing or extra rows")
    return numeric


def total(rows, codes, phases):
    group = [rows[(k, p)] for k in codes for p in phases]
    return {key: sum(r[key] for r in group) for key in group[0]} if group else {}


def rule(s, n, minimum, pct):
    return "short" if n < minimum else ("pass" if s * 100 >= n * pct else "miss")


def audit(raw):
    intervals = parsed(raw["affine.csv"])
    require(
        len(intervals) == 6 and sum(int(v["visits"]) for v in intervals if v["first"] == "2") == 192,
        "Clock comparison coverage",
    )
    model = parsed(raw["static_fit.csv"])
    require(
        len(model) == 14
        and sum(int(t["visits"]) for t in model) == 50
        and sum(int(t["pairs"]) for t in model) == 67,
        "Static calibration coverage",
    )
    for unit in ("sample", "mas"):
        require(sum(int(t[unit + "_maximum"]) for t in model) == 18, "Changed correction ceiling")
    print(
        "Two original stars, common detector offsets and a free clock per visit at 0.2 mas, maximum 18 of 50."
    )
    controls = controls_table(parsed(raw["controls.csv"]))
    rows = read_counts(raw["strips.csv"], controls)
    steps = parsed(raw["steps.csv"])
    require(
        len(steps) == len(rows) * 6
        and {(r["star"], r["period"], int(r["first"])) for r in steps}
        == {(k, p, j) for k, p in rows for j in range(2, 8)},
        "Missing detector step",
    )
    for r in steps:
        counts = rows[(r["star"], r["period"])]
        require(
            int(r["first"]) + 1 == int(r["second"])
            and 0 <= int(r["regular"]) + int(r["wide"]) <= int(r["available"]) <= counts["offered"]
            and counts["six"] <= int(r["available"])
            and counts["six_regular"] <= int(r["regular"])
            and counts["six_wide"] <= int(r["wide"]),
            "Step counts inconsistent",
        )
    reference = parsed(raw["forecast.csv"])
    require(
        sum(int(x["late"]) for x in reference) == 141
        and len(reference) == 14
        and {(int(x["telescope"]), int(x["row"])) for x in reference}
        == {(f, r) for f in (1, 2) for r in range(1, 8)},
        "Forecast coverage",
    )
    print("Input unit is one visit. A short comparison cannot pass.")
    primary = [k for k in controls if k[1] in "PMC"]
    additional = [k for k in controls if k not in primary]
    supported = []
    misses = []
    for k in primary:
        a = total(rows, [k], ORIGINAL)
        b = rows[(k, "late")]
        u = rule(a["large"], a["compared"], 4, 80)
        v = rule(b["stable"], b["compared"], 20, 95)
        if "short" not in (u, v):
            supported.append(k)
        if "miss" in (u, v):
            misses.append(k)
        print(
            f"  {k}   original {a['large']}/{a['compared']} {u}   "
            f"later {b['stable']}/{b['compared']} {v}"
        )
    fields = sorted({k[:2] for k in supported if k[:2] + "1" in supported and k[:2] + "2" in supported})
    enough = all(sum(k[0] == h for k in fields) >= 2 for h in "NS")
    print(
        "Primary two-draw comparison",
        "miss" if misses else ("pass" if enough else "short"),
        "on fields with both draws",
        fields,
    )
    for label, subset, periods in (
        ("Earlier poles", [k for k in primary if k[1] == "P"], ["early"]),
        ("Original", primary, ORIGINAL),
        ("Transition at poles", [k for k in primary if k[1] == "P"], CHANGE),
        ("Ordinary, added fields", additional, ["ordinary"]),
        ("Later, primary", primary, ["late"]),
        ("Later, added", additional, ["late"]),
    ):
        if not subset:
            continue
        r = total(rows, subset, periods)
        print(
            f"{label}   {r['offered']} delivered keys, {r['compared']} compared, "
            f"{r['large']} large, {r['stable']} stable, {r['predicted']} pass the early forecast"
        )
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw", type=Path, help="Recompute five tables from the public source list and DR4 files"
    )
    parser.add_argument(
        "--fetch", action="store_true", help="Also obtain missing files serially from ESA"
    )
    opts = parser.parse_args()
    if opts.fetch and opts.raw is None:
        parser.error("--fetch needs --raw FOLDER")
    raw = load_tables()
    controls = audit(raw)
    if opts.fetch:
        gaia.fetch(opts.raw, archive_urls(controls))
    if opts.raw:
        for name, data in measure(opts.raw, controls).items():
            require(data == raw[name], "Recomputed values differ in " + name)
        print("All forecast, period and adjacent detector values reproduced from DR4 files.")


if __name__ == "__main__":
    main()
