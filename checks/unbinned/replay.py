"""Check the same-sample design. No network requests or measured-distance fitting."""

import argparse
import json
from pathlib import Path
import os
from common import HERE, regular, require, PINS

for env in (
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[env] = "1"


def example():
    data = json.loads(regular(HERE / "calculator.json"))
    rows = {}
    for side, rec in data.items():
        series = {}
        for limit in (0.0, 0.004, 0.010, 0.025):
            values = {}
            for mode, row in rec.items():
                step = row["shift"]
                delta = max(-2 * limit, min(2 * limit, step))
                values[mode] = row["base2"] + row["information"] * delta * (
                    delta - 2 * step
                )
            require(
                values["full"] + 1e-10 >= values["plus"] >= values["spline"] - 1e-10
                and min(values.values()) > 0,
                "comparison",
            )
            series[str(limit)] = values
        rows[side] = series
    return rows


def full(folder):
    from reference import bao
    import audit3
    import independent
    import certified
    import projections
    import table
    import controls
    import roundoff
    import calculator
    from boundary import direct
    from joint3 import joint
    from contextlib import redirect_stdout
    from io import StringIO

    for name in PINS:
        regular(HERE / name)
    bao.load(folder)
    audit3._inputs = folder
    info = audit3.check()
    require(
        info["n"] == 2884
        and info["repeats"]["keys"] == 2742
        and info["cuts"]["all"]["rank"] == 23
        and info["cuts"]["middle"]["n"] == 2197,
        "membership",
    )
    with redirect_stdout(StringIO()):
        pairs = independent.recheck()
        upper = projections.replay()
        refined = projections.replay(True)
        other = projections.replay("polished")
        scores = table.run()
        rule = certified.run()
        budget = roundoff.verify()
        tests = controls.run()
        numbers = calculator.numbers()
        _, z, _, p = audit3.load_data()
        val, args = certified.cuts(z, p, json.loads(regular(HERE / "step-score.json")))
        base, edges = joint(*args[:4], *val["tilt"], verbose=True)
        pressure = direct(args[0], edges, base)
    require(
        abs(val["base"] - pressure["base"]) < 1e-9 and pressure["pairs"] == 740,
        "boundaries",
    )
    for sign, views in json.loads(regular(HERE / "calculator.json")).items():
        for mode, item in views.items():
            require(
                all(abs(v - numbers[sign][mode][k]) < 1e-7 for k, v in item.items()),
                "calculator inputs",
            )
    require(
        rule["primary"]["lower"] > 0.811
        and refined["0.00225-full"]["upper"] < 0.825
        and upper["all-free-spline"]["upper"] < 0.786
        and upper["middle-baseline-full"]["upper"] < 0.777
        and scores["near-spline-0.0-0.0-matter-release-0.0"]["lower"] > 0.883,
        "forecast",
    )
    require(
        0.684 < scores["middle-spline-0.0-0.0-matter-release-0.0"]["lower"]
        and 0.805 < scores["all-spline-0.004-0.0-matter-release-0.0"]["lower"]
        and 0.851 < scores["near-spline-0.01-0.0-matter-release-0.0"]["lower"]
        and 0.860 < scores["near-spline-0.004-0.0-matter-release-arbitrary"]["lower"]
        and pairs["single_caps"]["near-baseline"] < 0.931
        and pairs["single_caps"]["all-baseline"] < 0.931
        and pairs["single_caps"]["low-baseline"] < 0.926
        and pairs["single_caps"]["first-baseline"] < 0.931
        and pairs["single_caps"]["all-broad"] < 0.123
        and pairs["single_caps"]["all-narrow"] < 0.381,
        "printed comparisons",
    )
    return dict(
        audit=info,
        independent=pairs,
        upper=upper,
        improved=refined,
        recheck=other,
        guarantees=scores,
        step=rule,
        budget=budget,
        controls=tests,
        calculator=numbers,
        boundaries=pressure,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--inputs", type=Path, help="folder with the two acoustic and two Unite files"
    )
    p.add_argument("--json", action="store_true", help="print all checks")
    opt = p.parse_args()
    result = example() if not opt.inputs else full(opt.inputs)
    if opt.inputs and not opt.json:
        result = dict(
            three_contrasts_lower=result["step"]["primary"]["lower"],
            all_data_upper=result["improved"]["0.00225-full"]["upper"],
            spline_upper=result["upper"]["all-free-spline"]["upper"],
            above_point_ten_upper=result["upper"]["middle-baseline-full"]["upper"],
        )
    elif not opt.inputs and not opt.json:
        print(
            "One fixed decreasing rival, squared distances. This checks the calculator only."
        )
        result = result["down"]
    print(json.dumps(result, allow_nan=False, sort_keys=True, indent=2))
