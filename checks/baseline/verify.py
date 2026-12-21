"""Optional original-unit verification. Run as python3 -B -m checks.baseline.verify --spot or --full."""

import argparse
from math import isclose
import os

# Set thread limits before importing the libraries that read them.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
from .common import require, load, lookups
from . import supply, windows, full_state, early_motion, transfers, forecast, anchor
from . import calibration, projection_loss as proj
from .sky import Sky
from .cells import SIZES
from .summed import census, selected
from .refine import tally_extra


def compare(calc, ref, path):
    """All count, label, decision and signature fields must match exactly."""
    if isinstance(ref, dict):
        require(set(calc) == set(ref), path + " keys")
        for k, v in ref.items():
            compare(calc[k], v, path + "/" + str(k))
    elif isinstance(ref, list):
        require(len(calc) == len(ref), path + " length")
        for i, (u, v) in enumerate(zip(calc, ref)):
            compare(u, v, path + "/" + str(i))
    elif isinstance(ref, float):
        require(isclose(calc, ref, rel_tol=1e-8, abs_tol=5.0e-9), path)
    else:
        require(calc == ref, path)


def check_rule(cost, expected, label):
    for k in ("at", "costs"):
        compare(cost[k], expected[k], label + "/" + k)
    for i, (r, ref) in enumerate(zip(cost["rows"], expected["rows"])):
        for key in ("M", "v", "width", "tilts"):
            compare(r[key], ref[key], label + "/" + str(i) + "/" + key)
        c = r["upper"]
        mean = [
            min(4.5, max(c[j + 2 : j + 4]) / (-c[j + 1])) for j in range(0, len(c), 5)
        ]
        compare(mean, ref["absolute_mean"], label + "/means")
        if "joint" in ref:
            compare(r["joint"]["upper"], ref["joint"]["upper"], label + "/coupling")
            compare(r["joint"]["theta"], ref["joint"]["theta"], label + "/coefficients")


def chronology(evidence, prices):
    compare(supply.attempts(), evidence["supply"]["scales"], "scale")
    compare(full_state.evaluate(), evidence["states"], "state")
    compare(windows.evaluate(), evidence["windows"], "window")
    compare(early_motion.evaluate(), evidence["early"], "old motion")
    config = forecast.PARAM
    data, columns, norm = forecast.measure(
        config["seed"], "short", config["proposals"], True
    )
    score = float(lookups("short")["profile"][columns].sum())
    test = prices["short"]["profile"]["at"][0]
    z = score + test["tau"] * norm
    result = dict(
        data=data,
        score=score,
        dither=float(norm),
        statistic=z,
        threshold=test["threshold"],
        decision=bool(z >= test["threshold"] and data["members"] == 800),
    )
    compare(result, evidence["held"], "prediction")
    print(
        "Reproduced two time windows, overlap, old observation and single prediction",
        flush=True,
    )


def projection(k, evidence):
    sky = Sky(k)
    coeff = np.asarray(load("rules")["opponents"][k])
    require(coeff.min() >= 0 and np.max(abs(coeff.sum(axis=2) - 1)) < 1e-10, "simplex")
    coeff[:, :, 1:] *= 0.965
    coeff[:, :, 0] = 1 - coeff[:, :, 1:].sum(axis=2)
    rows = [proj.generate(sky, coeff[i], s, i) for i, s in enumerate(proj.SEEDS[k])]
    test = proj.schur(sky.p)
    value = dict(kernel=k, instrument=test, arms=rows, price=proj.solve(rows, test))
    compare(value, evidence[k]["projection"], "continuous projection")
    print("Reproduced the unrounded projection bound", k, flush=True)


def together(k, evidence, prices, full):
    blocks = calibration.CONFIG["blocks"] if full else 1
    t = tally_extra(k, list(SIZES) + ["profile", "profile4"], blocks)
    if full:
        compare(census(t), evidence[k]["census"], k + "/counts")
        scores = lookups(k)
        for key in calibration.KEYS:
            counts = selected(t[key.removeprefix("clean-")])
            cost = calibration.question(k, key, counts, scores[key], calibration.M)
            check_rule(cost, prices[k][key], k + "/" + key)
            if key == "profile":
                compare(
                    supply.calculate(k, cost),
                    evidence["supply"]["resources"][k],
                    "independent supply",
                )
        print("Reproduced all ten decisions and thresholds", k, flush=True)
        projection(k, evidence)
    else:
        require(
            t["new"].sum() > 0 and t["profile"].shape[-1] == 1200, "empty demonstration"
        )


def single(prices, evidence, full):
    anchor.test_units(n=1000)
    t = anchor.tables(anchor.BLOCKS if full else 1, anchor.SEED)
    rule = lookups("long")["profile4"]
    if not full:
        return
    ref = evidence["single"]
    compare(t.sum(axis=(1, 3)).tolist(), ref["admission"], "single admission")
    compare(
        t[:, :, :, 1056:].sum(axis=(1, 3)).tolist(),
        ref["censored"],
        "single speed loss",
    )
    for r in anchor.ROLES:
        n = 25 if r == 0 else 49
        data = np.empty((2, 84, n, 1201))
        data[:, :, :25, :1200] = t[:, :, :25] * 0.80
        if r:
            data[:, :, 25:, :1200] = 0.8 * ((1 - r) * t[:, :, 1:25] + r * t[:, :, 25:])
        data[:, :, :, 1200] = 0.2 * t[:, :, :n].sum(axis=-1)
        key = str(r)
        q = calibration.question(
            "anchor-" + key, "profile4", data, rule, anchor.BLOCKS * anchor.SIZE
        )
        check_rule(q, prices["single"][key], "one position " + key)
        if not r:
            compare(
                anchor.challenge(t, rule, q["at"][0]),
                ref["failure"],
                "unmeasured partner",
            )
    print("Reproduced all five one-star prices and two contrary checks", flush=True)


def main():
    parser = argparse.ArgumentParser()
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument(
        "--spot",
        action="store_true",
        help="small controls plus the analytic and prediction checks",
    )
    modes.add_argument(
        "--full", action="store_true", help="also repeat all simulation banks"
    )
    arg = parser.parse_args()
    data = load("evidence")
    prices = load("prices")
    chronology(data, prices)
    for k in calibration.RELEASES:
        together(k, data, prices, arg.full)
    single(prices, data, arg.full)
    for i in (0, 1):
        example = transfers.audit(
            i,
            transfers.REPEATS if arg.full else 1,
            transfers.D["audit"]["seed"],
            trace=False,
        )
        if arg.full:
            compare(example, data["transfer"][i], "sensitivity/" + str(i))
    if arg.full:
        print("All 25 rules, both projection bounds and 48 survey checks reproduced.")
    else:
        print("Small controls reproduced. Run --full to check population prices.")


if __name__ == "__main__":
    main()
