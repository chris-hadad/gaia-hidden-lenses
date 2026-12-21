"""Membership before matching, random recovery of records and sensitivity to selective losses."""

from math import log, pi
import numpy as np
from scipy.stats import binom
from .common import require, sha, pack, lookups
from .tails import trial, sufficient
from .validate_tail import verify_risk

RATE = log(1.5) / log(125000 / 3800)
FLOOR = RATE * (1 - 0.006871 - 0.0021) - 1.0e-15
UPPER = RATE * 1.0021 + 1.0e-15


def change(row, scores, completion, gap):
    """Lower independent delivery, then allow a mean absolute deviation about that rate."""
    require(0 < completion <= 0.8 and 0 <= gap <= 0.4, "delivery")
    mix = completion / 0.8
    x = scores[:, None] * (1 - 2 * row["arm"])
    f = np.exp(x * np.array(row["tilts"]))

    def transfer(upper, F):
        # Last label is the missing packet. E(probability - completion)=0.
        return mix * upper + (1 - mix) * F[-1] + gap * 0.5 * np.ptp(F, axis=0) + 1e-10

    out = np.asarray(row["upper"]).reshape(-1, 5)
    array = np.column_stack(
        [
            transfer(out[:, j], G)
            for j, G in enumerate((f, -f, f * x, -f * x, -f * x * x))
        ]
    )
    M = transfer(np.array(row["M"]), f)
    require(max(array[:, 1]) < 0, "tilt")
    v = np.maximum(
        0.0,
        -array[:, 4] / M
        - (np.maximum(array[:, 2], array[:, 3]) / array[:, 1]) ** 2
        - 1e-8,
    )
    extra = row["joint"]
    top = [
        transfer(np.asarray(bound), f * (1 - b * x * x)).tolist()
        for b, bound in zip(extra["theta"], extra["upper"])
    ]
    return row | dict(
        upper=array.flatten().tolist(),
        M=M.tolist(),
        v=v.tolist(),
        joint={"theta": extra["theta"], "upper": top},
        score_id=sha(pack([row["score_id"], completion, gap])),
    )


def bin_price(n, p, target):
    require(n >= 1 and 0 < p < 1 and 0 < target < 1, "target")
    lo = n - 1
    hi = int(3 * n / p) + 1

    def supply(k):
        return float(binom.sf(n - 1, k, p))

    require(supply(hi) > target, "bracket")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if supply(mid) >= target:
            hi = mid
        else:
            lo = mid
    require(supply(hi) >= target > supply(hi - 1), "price")
    return dict(proposals=hi, supply=supply(hi), previous=supply(hi - 1))


def calculate(k, rule):
    key = "profile"
    score = lookups(k)[key]
    ind = rule["at"][0]["power"]
    require(0.8 < ind <= 1.0, "reference")
    supplies = []
    for q in [1.0, 0.25, 0.05, 0.01, 0.001]:
        p = q * FLOOR
        hard = bin_price(800, p, 0.80000001 / ind)
        supplies.append(
            dict(
                independent_pass=q,
                full=hard,
                overall=ind * hard["supply"],
                supply99=bin_price(800, p, 0.99000001),
            )
        )
    budgets = []
    for comp, gap in [
        (v, 0.0) for v in (0.10, 0.25, 0.40, 0.50, 0.60, 0.65, 0.70, 0.75, 0.80)
    ] + [
        (0.8, v) for v in (0.0005, 0.001, 0.002, 0.003, 0.005, 0.01, 0.02, 0.03, 0.05)
    ]:
        rows = [change(r, score, comp, gap) for r in rule["rows"]]
        at = trial(rows, 800)
        cost = sufficient(rows, 0.01)
        verify_risk(rows, [at, cost])
        budgets.append(
            dict(
                independent_or_average=comp,
                absolute_error=gap,
                threshold=at["threshold"],
                power=at["power"],
                price=cost.get("n"),
                price_threshold=cost.get("threshold"),
                price_floor=cost.get("power"),
            )
        )
    group = trial(rule["rows"], 160)
    return dict(nominal=ind, group=group, supplies=supplies, calibration=budgets)


def attempts():
    # Independent use of the parent scale and published luminosity relation. No stellar fit.
    def dwarf(m):
        magnitude = (
            -2.59
            + 4.77 * np.exp(-(m - 0.076) / 0.03)
            + 16.98 * np.exp(-(m - 0.076) / 1.38)
        )
        return dict(
            mass=m,
            absolute=float(magnitude),
            apparent_150=float(magnitude + 5 * np.log10(15)),
            distance_124_pc=float(10 * 10 ** ((12.4 - magnitude) / 5)),
        )

    rows = [dwarf(m) for m in [0.4, 0.5, 0.6]]
    # Constant motion and perspective scales.
    conv = 4.74047 * 0.15
    r = 12000.0
    d = 150 * 648000 / pi
    km = 149597870.7
    year = 365.25 * 86400
    perspective = 2 * 30 * 30 / (d * km) * year * 26.25
    tide = 2 * 0.54 * 1.3225 / 0.6
    return dict(
        dwarfs=rows,
        common_velocity_ms=30000 * r / d,
        perspective_change_ms=1000 * perspective,
        per_kms_ms=1000 * perspective / 30,
        depth_example_ms=30000 * 4000 / d,
        tilt_speed_ms=1000 * conv * 0.006,
        force_ratio_now=tide * (17.23 / (7990 - 17.23)) ** 3,
        force_ratio_peri=tide * (17.23 / (380 - 17.23)) ** 3,
        geometry=[FLOOR, UPPER],
        mass_limit=0.3225 / 2.3225,
        dilation=4 ** (1 / 3),
    )
