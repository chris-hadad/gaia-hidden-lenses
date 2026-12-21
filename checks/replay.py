"""Recompute the quantitative statements of the artificial wide-pair study."""

from bounds import require
import clocks
import cosines
import correction
import figure
import power
import radial
import replacement
import steady
from companions import display, evidence
from shifts import certificate, figure as line_figure
from baseline import summary as baseline, figure as time_figure


def run():
    stress = cosines.check()
    require(
        abs(stress[1]["cosine"]) < 6 * stress[1]["cosine_se"]
        and stress[1]["survivors"] > 0.003
        and stress[2]["window"] > 0.015
        and stress[3]["window"] < 0,
        "screening control",
    )
    print("Four illustrative comparisons", stress, flush=True)
    for fixed in (False, True):
        table = replacement.prove(fixed)
        require(table["upper_tv"] < (0.242 if fixed else 0.238), "distance threshold")
        print("Conditional window" if fixed else "Wider window", table, flush=True)
    print("Steady populations", steady.obstruction(), flush=True)
    out = power.run()
    scale = out["scale"]
    for r in out["blocks"]:
        if r["n"] <= 5400:
            require(r["upper"] * 5 < scale * 4, "earlier size")
    for r in out["fixed"]:
        n = r["n"]
        if n in (5400, 6000, 8192):
            print("Power", n, r["lower"] / scale, r["upper"] / scale)
    require(
        all(r["lower"] * 5 > scale * 4 for r in out["fixed"] if r["n"] >= 6000), "power"
    )
    print("Speed check", radial.prove()["margin"])
    record = clocks.evaluate()
    for sd, (n, k) in zip(
        (0.02, 0.04, 0.08, 0.16), ((27, 7), (55, 14), (141, 38), (443, 142))
    ):
        row = record["prices"][sd]
        require(
            (row["n"], row["k"]) == (n, k)
            and row["size"] <= 0.01
            and row["best_earlier"] < 0.8 <= row["power"],
            "count price",
        )
        print("Two spans", sd, n, k, row["size"], row["power"])
    result = correction.verify()
    print("Period range and mixture", result, correction.single_failure())
    m, se = clocks.failure()
    require(m - 5 * se > 0.010, "fixed mass-ratio sensitivity")
    print("Changed mass-ratio example, mean and estimated standard error", m, se)
    print("Illustration and calibration grid", figure.verify())
    print("Physical companion study", evidence.check())
    print("Occurrence grid per gravity", display.verify())
    print("Velocity references and timing", certificate.check())
    print("Schedule settings", line_figure.verify())
    print("Two mission fits and missing pairs", baseline.check())
    print("Comparison overview", time_figure.check())
    print("All numerical checks passed. No observations used.")


if __name__ == "__main__":
    run()
