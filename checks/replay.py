"""Verify the distance note with Python alone. This reader never connects to the network."""

import argparse
from decimal import Decimal as D
import json
from pathlib import Path
import sys

import calibrate
import duality
import edges
import independent
import joint
import linear
import measure
import one_more
import slope
import variants
import windows
from analytic import moments, normal_check, require, M0
from bounds import power, price

ROOT = Path(__file__).resolve().parents[1]
BANDS = (D(".28"), D(".288"))
LIMITS = {".00225": (".00835", ".0095"), "joint": (".0089", ".0101")}


def proposals(name):
    return json.loads((ROOT / "proposals" / (name + ".json")).read_bytes())


def rising(metrics):
    rows = proposals("linear")
    have = {(r["case"], r["metric"], D(r["m"])) for r in rows}
    required = {
        (kind, mode, m)
        for kind in linear.KINDS
        for mode in (("release", "paper") if kind == "ideal" else ("release",))
        for m in (linear.FLOORS if kind in ("ideal", "contrasts") else BANDS)
    }
    require(have == required and len(have) == len(rows), "linear comparison list")
    return [
        linear.rising(r["case"], r["metric"], D(r["m"]), r["q"], r["w"])
        for r in rows
        if r["metric"] in metrics
    ]


def single():
    """Reconstruct each joint history, including its actual first integral."""
    raw = proposals("single")
    rows = raw["witnesses"]
    require(len(rows) == 45, "witness count")
    base, exact, cal = {}, {}, {}
    for row in rows:
        t = variants.reconstruct(row)
        require(
            t.bgs
            and t.kind == "ideal"
            and t.metric == "release"
            and t.boost == "1"
            and not t.dual
            and D(row["lo"]) in linear.FLOORS
            and D(row["hi"]) == (M0 if D(row["lo"]) == M0 else D(".31")),
            "single design",
        )
        if not row["up"]:
            if not row["constant"]:
                require(D(row["m"]) >= BANDS[1], "second matter band")
            continue
        if t.extra == "none":
            base[row["lo"]] = calibrate.rising_fixed(row)
        if t.extra == "exact-P":
            exact[D(row["lo"])] = D(row["upper"][1])
        if t.has_m:
            key = t.sd if t.extra == "matter" else t.extra
            cal[key] = calibrate.calibrated_cover(row)
            require(
                D(cal[key]["power"]) <= D(row["power_cap"][1]),
                "separation versus rival",
            )
    require(
        set(cal) == {".001", ".00225", ".005", "joint", "same-fixed"}
        and set(map(D, base)) == set(linear.FLOORS) == set(exact),
        "calibration roster",
    )
    scaled = []
    settings = raw["scaled"]
    require(len(settings) == 4, "precision comparison")
    for r in settings:
        m, f = D(r["m"]), D(r["boost"])
        require(
            m in BANDS and f == (D("6.71") if m == BANDS[0] else D("2.44")), "BAO price"
        )
        down = calibrate.down_score(
            sd=r["anchor_sd"], boost=r["boost"], radius="5.8", w=r["w"]
        )
        p = power(D(base[str(m)]["margin"][0]) * f) + D(down["power"]) - 1
        require(p.lo > D(".8"), "BAO precision")
        scaled.append(
            dict(
                m=str(m),
                factor=str(f),
                necessary=price(exact[m]).show(8)[0],
                p_sd=r["anchor_sd"],
                lower=p.show(9)[0],
                falling=down,
            )
        )
    anchors = proposals("early")
    require([r["extra"] for r in anchors] == ["P", "T05", "T10", "T20"], "early scores")
    falling = {
        r["extra"]: calibrate.down_score(which=r["extra"], w=r["w"]) for r in anchors
    }
    return dict(
        checked=len(rows),
        falling=falling,
        rising=base,
        calibrated=cal,
        improved=scaled,
        single_costs=[calibrate.extra_cap(x) for x in variants.EXTRAS],
    )


def paired(cal):
    data = proposals("paired")
    require(data.keys() == LIMITS.keys(), "paired likelihoods")
    checks = {}
    for law, (good, bad) in LIMITS.items():
        given = data[law]
        expected = [
            ("0", ".005"),
            ("0", ".008"),
            ("0", good),
            (".05", ".005"),
            (".10", ".002"),
        ]
        require(
            [(r["z"], r["sd"]) for r in given["scores"]] == expected, "anchor roster"
        )
        trials = []
        for r in given["scores"]:
            down = joint.joint_down(law, r["sd"], z=r["z"], w=r["weights"])
            values = joint.combine(cal[law], down)
            if r["z"] == "0":
                require(D(values["lower"]) > D(".80"), "anchor power")
            if r["sd"] == ".005":
                cases = [
                    (".0001", "0", "0"),
                    (".0003", "0", "0"),
                    (".0005", "0", "0"),
                    (".001", "0", "0"),
                    ("0", ".0005", "0"),
                    ("0", "0", ".001"),
                ]
                values["sensitivity"] = [
                    joint.combine(cal[law], down, *case) for case in cases
                ]
            trials.append(dict(decision=down, reach=values))
        bounds = []
        require([r["p_sd"] for r in given["rivals"]] == [".005", bad], "upper bounds")
        for item in given["rivals"]:
            for r in item["rows"]:
                require(
                    r["kind"] == "ideal"
                    and r["metric"] == "release"
                    and r["boost"] == "1"
                    and BANDS[1] <= D(r["m"]) <= D(".31")
                    and not r["constant"],
                    "rival scope",
                )
            bound = duality.bound(law, **item)
            bounds.append(bound)
        require(D(bounds[1]["joint_upper"]) < D(".8"), "insufficient calibration")
        require(
            D(trials[0]["reach"]["lower"]) <= D(bounds[0]["joint_upper"]),
            "inconsistent power",
        )
        checks[law] = dict(tests=trials, ceilings=bounds)
    return checks


def window_checks(rows):
    tests = []
    for kind, r in zip(("overlap", "shifted"), proposals("windows"), strict=True):
        require(r["kind"] == kind, "window label")
        pair = linear.exact_window(kind, D(".308"), r["pair_levels"])
        combined = windows.certify(
            kind, r["with_volume"], [s for s in rows if s["case"] == kind]
        )
        require(D(combined["at_sufficient"]) >= D(".8"), "window price")
        tests.append(dict(pairs=pair, with_volume=combined))
    return tests


def verify(directory=None):
    metrics = ["paper"]
    if directory is not None:
        measure.load(directory)
        metrics.append("release")
    out = dict(
        moment_defect=moments(),
        normal_threshold=normal_check(),
        first=linear.first_match(),
        edges=edges.results(),
        independent=independent.check(),
        slopes=[slope.bounds(*args) for args in slope.CUTS],
        gentle={name: slope.gentle(name) for name in metrics},
        one_extra=one_more.results(metrics),
        linear=rising(metrics),
    )
    if directory is not None:
        out["windows"] = window_checks(out["linear"])
        out["single"] = single()
        out["paired"] = paired(out["single"]["calibrated"])
    return out


def display(doc):
    print(
        "Controlled forecasts at a 5% false-positive limit. No observed distance fitted."
    )
    print("Exact copy at m = 0.309, all 13 ratios. A separate integration found")
    print(f"maximum absolute difference {doc['independent']['max_error']:.3g}.")
    print("Decreasing copy, matter thresholds in closure")
    for n, r in doc["edges"]["decreasing"].items():
        print(
            n, "ratios, lower edge", r["minimum"], "upper edge", doc["edges"]["last_m"]
        )
    for r in doc["slopes"]:
        print(r["rows"], "ratios, required maximum logarithmic slope", r["slope"])
    for name, info in doc["gentle"].items():
        print(name, "gentler rival, upper power", info["smooth_power_cap"])
        print(
            name,
            "one extra distance at low redshift, uniform upper powers",
            [r[name]["power_at_most"] for r in doc["one_extra"]],
        )
    print("Rising family only. Metric, response, minimum m, distance, power")
    for r in doc["linear"]:
        print(r["metric"], r["case"], r["m"], r["distance"], r["power"])
    if "windows" not in doc:
        print(
            "Paper checks passed. Supply --release DIR for the separate v2.6 calculations."
        )
        return
    for row in doc["windows"]:
        w = row["with_volume"]
        print(
            w["kind"],
            "plus volume, precision needed between",
            w["necessary_factor"],
            "and",
            w["sufficient_factor"],
        )
    for law, rec in doc["paired"].items():
        print("Two calibrations,", "fixed ruler" if law == ".00225" else "shared ruler")
        for case in rec["tests"]:
            d = case["decision"]
            print(
                "  Anchor z",
                d["z"],
                "fractional SD",
                d["sd"],
                "power at least",
                case["reach"]["lower"],
            )
        for bound in rec["ceilings"]:
            print(
                "  Present anchor SD",
                bound["p_sd"],
                "power at most",
                bound["joint_upper"],
            )
    print("Paper and v2.6 checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--release", type=Path, help="directory with both pinned v2.6 text files"
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="include all checked margins and score details",
    )
    args = parser.parse_args()
    try:
        doc = verify(args.release)
    except (ValueError, ArithmeticError, OSError) as error:
        sys.exit(f"Check failed. {error}")
    if args.json:
        print(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False))
    else:
        display(doc)


if __name__ == "__main__":
    main()
