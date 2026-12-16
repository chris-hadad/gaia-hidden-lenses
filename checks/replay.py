"""Audit the complete derived table or reproduce it from Gaia DR4 products."""

import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
from statistics import median

from gaia import PAIRS, fetch, require
from detections import check_near, log_urls, check_logs
import windows
import profiles

ROOT = Path(__file__).resolve().parents[1]
DIGEST = "2502c04aa9f03a36f11cab06f3561ce899e7e44b3a4be24e833e5b51b6232a10"
MAG_DIFF = {"0834": 0.20, "0996": 0.12}


def read_table(path=ROOT / "data/visits.csv"):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == DIGEST, "Changed derived table")
    rows = []
    for row in csv.DictReader(io.StringIO(data.decode("ascii"))):
        for k in row.keys() - {"phase", "event"}:
            row[k] = float(row[k]) if row[k] else None
        rows.append(row)
    return rows


def check_raw(directory, rows, near):
    from measure import table

    links = {(v["event"], int(v["transit_id"])): float(v["day"]) for v in near}
    audit = table(directory, links)
    for i, (x, y) in enumerate(zip(audit, rows, strict=True)):
        require(x.keys() == y.keys(), "Different measurement schema")
        for k, v in x.items():
            same = (
                v == y[k] if v is None or y[k] is None or isinstance(v, str) else abs(v - y[k]) < 2.0e-6
            )
            require(same, f"Reproduction differs at row {i + 1} in {k}")
    print("All derived cells reproduced from DR4 files.")


def classify(x):
    return "near" if abs(x["separation"]) <= 95 else "far" if abs(x["separation"]) >= 300 else "middle"


def audit(rows):
    require(len(rows) == 200 and set(x["event"] for x in rows) == PAIRS.keys(), "Wrong sample")
    for key in PAIRS:
        sample = [x for x in rows if x["event"] == key]
        require(all(a["day"] < b["day"] for a, b in zip(sample, sample[1:])), "Time order")
        q = 10 ** (-0.4 * MAG_DIFF[key])
        for v in sample:
            require(
                math.isclose(v["prediction"], v["separation"] * q / (1 + q), abs_tol=1.0e-7),
                "Full overlap prediction",
            )
        late = [x for x in sample if x["phase"] == "late"]
        near = [x for x in late if classify(x) == "near"]
        group = {x["group"] for x in near}
        actual = [x["residual"] for x in near]
        model = [x["prediction"] for x in near]
        err = [abs(y - h) for y, h in zip(actual, model)]
        signs = sum(y * h > 0 for y, h in zip(actual, model))
        bright = [x for x in near if x["g_ratio"] is not None and x["g_ratio"] > 1.25]
        ratios = [x["g_ratio"] for x in near if x["g_ratio"] is not None]
        print(f"#{key} full-overlap G ratio {1 + q:.3f}")
        if ratios:
            print(
                f"Later close G range {min(ratios):.3f} to {max(ratios):.3f}, median "
                f"{median(ratios):.3f}, below forecast {sum(v < 1 + q for v in ratios)}/{len(ratios)}"
            )
        else:
            print("Later close G prediction untested")
        print("Later close Sky Mapper ratios below 0.75:", sum(x["sm_ratio"] < 0.75 for x in near))
        results = (
            len(sample),
            len(near),
            len(group),
            signs,
            len(bright),
            len({x["group"] for x in bright}),
        )
        require(
            results == ((99, 5, 4, 5, 4, 3) if key == "0834" else (101, 6, 5, 6, 0, 0)), "Visit counts"
        )
        require(
            all(not x["alarm"] and x["blended"] and not x["agis_count"] for x in near),
            "Detector diagnostics changed",
        )
        print(f"#{key}  {signs}/{len(near)} late near signs, {len(group)} groups")
        errors = [
            abs(
                median(x["residual"] for x in near if x["group"] == j)
                - median(x["prediction"] for x in near if x["group"] == j)
            )
            for j in group
        ]
        print(f"Median error between group medians: {median(errors):.3f} mas")
        if bright:
            full = [abs(v["residual"] - v["prediction"]) for v in bright]
            inferred = [abs(v["residual"] - v["separation"] * (1 - 1 / v["g_ratio"])) for v in bright]
            print(
                f"Median error on bright late near visits: full {median(full):.3f}, "
                f"using the observed G ratio {median(inferred):.3f} mas"
            )
        print(
            f"Median absolute error in mas: pair {median(err):.3f}, zero {median(map(abs, actual)):.3f}"
        )
        print("  period   geometry    rows     G>1.25   AF>1.25    SM>1.25   same peak")
        for period in ("early", "between", "late"):
            for region in ("near", "middle", "far"):
                part = [x for x in sample if x["phase"] == period and classify(x) == region]
                if not part:
                    continue
                cells = []
                for channel in ("g_ratio", "af_ratio", "sm_ratio"):
                    obs = [x[channel] for x in part if x[channel] is not None]
                    cells.append(f"{sum(v > 1.25 for v in obs)}/{len(obs)}" if obs else "missing")
                print(
                    f"  {period:7}  {region:7}  {len(part):6}"
                    + "".join(f"{z:>11}" for z in cells)
                    + f"{sum(int(x['blended']) for x in part):11}"
                )
        worst = max(
            (x for x in late if classify(x) == "middle" and x["residual"] is not None),
            key=lambda x: abs(x["residual"]),
        )
        print(f"Largest intermediate offset: {worst['residual']:.3f} mas on day {worst['day']:.3f}")
        for x in near:
            g = "missing" if x["g_ratio"] is None else f"{x['g_ratio']:.3f}"
            print(
                f"  {x['day']:.3f}  predict {x['prediction']:+7.2f}  observed {x['residual']:+7.2f}"
                f"  G {g:>7}  AF {x['af_ratio']:.3f}  SM {x['sm_ratio']:.3f}"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw", type=Path, help="Rebuild from a directory of eight ESA files (requires NumPy)"
    )
    parser.add_argument(
        "--fetch", action="store_true", help="Download missing inputs into --raw from ESA"
    )
    parser.add_argument(
        "--onboard", action="store_true", help="Check the six additional onboard queries"
    )
    parser.add_argument("--pairs", action="store_true", help="Check the additional joint-pair query")
    parser.add_argument("--profiles", action="store_true", help="Refit the strips with NumPy and SciPy")
    args = parser.parse_args()
    if args.fetch and args.raw is None:
        parser.error("--fetch needs --raw FOLDER")
    data = read_table()
    audit(data)
    indices = windows.read_windows(data)
    windows.audit(data, indices)
    component = profiles.read_component(data)
    import strips
    strips.audit(strips.load_tables())
    import colours
    import exchange
    colours.audit()
    exchange.audit()
    import passage
    import forecast_counts
    passage.audit()
    forecast_counts.audit()
    import seasons
    seasons.audit()
    import two_masses
    import dr2
    two_masses.audit()
    dr2.audit()
    import annual
    annual.audit()
    import weights
    weights.audit()
    near = check_near(data)
    if (args.onboard or args.pairs or args.profiles) and not args.raw:
        parser.error("--onboard, --pairs and --profiles need --raw FOLDER")
    if args.fetch:
        extra = list(log_urls(near)) if args.onboard else []
        if args.pairs:
            extra.append(windows.pair_url())
        fetch(args.raw, extra)
    if args.raw:
        check_raw(args.raw, data, near)
        windows.check_raw(args.raw, indices)
        if args.onboard:
            check_logs(args.raw, near)
        if args.pairs:
            windows.joint_check(args.raw)
        if args.profiles:
            profiles.check_raw(args.raw, component)
