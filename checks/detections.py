"""Narrow, optional audit of the opposite field of view. No candidate sky search."""

from collections import Counter
import csv
import hashlib
from pathlib import Path
from urllib.parse import urlencode

from gaia import BASE, require, read

NEAR = Path(__file__).resolve().parents[1] / "data/near.csv"
DIGEST = "ef7c22cde376a982bfcf35d06164f330219c4256fafc5f1c0926666e951bafe4"
COLUMNS = ("transit_id", "res_ref_time", "virtual_object_flag")


def check_near(visits):
    require(hashlib.sha256(NEAR.read_bytes()).hexdigest() == DIGEST, "Changed detection table")
    with NEAR.open(encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    selected = {(x["event"], x["day"]): x["phase"] for x in visits if abs(x["separation"]) <= 95}
    require(len(rows) == len(selected) == len({r["transit_id"] for r in rows}) == 61, "Near sample size")
    require({(v["event"], float(v["day"])) for v in rows} == selected.keys(), "Visit linkage")
    counts = Counter()
    for v in rows:
        phase = selected[v["event"], float(v["day"])]
        counts[v["event"], phase, "n"] += 1
        for k in ["inner", "outer"]:
            counts[v["event"], phase, k] += int(v[k])
    for key in ("0834", "0996"):
        for p in ("early", "late"):
            n, i, o = (counts[key, p, x] for x in ("n", "inner", "outer"))
            print(f"#{key} {p}: {n} visits, {i} inner and {o} outer opposite-field warnings")
            require(i == 0 and o == int(key == "0834" and p == "early"), "Changed warning totals")
    return rows


def batches(rows):
    for index in range(0, len(rows), 12):
        yield f"log-{index // 12:02d}.xml", rows[index : index + 12]


def log_urls(rows):
    for name, batch in batches(rows):
        ranges = []
        for x in batch:
            t = int(x["transit_id"]) >> 17
            ranges.append(f"(transit_id BETWEEN {(t - 158) << 17} AND {((t + 159) << 17) - 1})")
        query = f"SELECT {','.join(COLUMNS)} FROM gaiadr4.onboard_detection_af_xp WHERE " + " OR ".join(
            ranges
        )
        yield (
            name,
            BASE
            + "tap-server/tap/sync?"
            + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable_plain", QUERY=query)),
        )


def parse_rows(path):
    _, t = read(path, True)
    names = [f.get("name") for f in t.findall("{*}FIELD")]
    require(len(names) == len(set(names)) and set(COLUMNS).issubset(names), "Detection schema")
    out = {}
    for row in t.find("{*}DATA/{*}TABLEDATA"):
        v = dict(zip(names, (x.text or "" for x in row), strict=True))
        i, lo, virtual = (int(v[k]) for k in COLUMNS)
        require(i > 0 and i not in out and 0 <= lo < 4096, "Invalid onboard detection")
        out[i] = (((i >> 17) * 4096 + lo) * 50, (i >> 15) & 3, (i >> 12) & 7, i & 4095, virtual)
    require(
        0 < len(out) < 50000 and int(t.get("nrows", len(out))) == len(out),
        "Missing or capped detections",
    )
    return out


def compare(batch, candidates):
    for v in batch:
        ref = int(v["transit_id"])
        t, field, row, pixel, artificial = candidates[ref]
        require(not artificial and field in (0, 1), "Expected a physical detection")
        for label, ms, ac in (("inner", 10, 12), ("outer", 20, 60)):
            warning = any(
                not virtual
                and f == 1 - field
                and r == row
                and abs(t - when) <= ms * 1_000_000
                and abs(p - pixel) <= ac
                for when, f, r, p, virtual in candidates.values()
            )
            require(warning == int(v[label]), "Changed proximity")


def check_logs(folder, rows):
    for name, batch in batches(rows):
        compare(batch, parse_rows(folder / name))
    print("Opposite-field check reproduced from onboard detections.")
