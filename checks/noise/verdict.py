"""Enforce the published directions of all main bounds. No observational inputs."""

from math import isfinite

from common import require

NAMES = ("scaled-release-none", "scaled-release-local")
LOWER = {
    "0.1": (0.7946, 0.7979),
    "0.2": (0.7969, 0.8003),
    "0.4": (0.8017, 0.8052),
    "0.6": (0.8065, 0.8100),
    "1.0": (0.8160, 0.8196),
}
ROBUST = {"0.4": (0.8004, 0.8038), "0.6": (0.8018, 0.8053), "1.0": (0.8048, 0.8084)}
LEVELS = {
    str(x) for x in (0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.25, 0.40, 0.60, 0.80, 1.0)
}


def guards(records):
    out = []
    for j, name in enumerate(NAMES):
        case = records["power"][name]
        power = case["calibrated"]
        uncertain = records["tolerance"][name]["uncertain"]
        lo = case["baseline"]["lower"]
        hi = case["ceiling"]["dual"]
        require(
            (0.7922, 0.7955)[j] <= lo <= hi <= (0.7952, 0.7984)[j]
            and set(power) == LEVELS
            and set(uncertain) == set(ROBUST)
            and all(power[k]["lower"] >= v[j] for k, v in LOWER.items())
            and all(uncertain[k]["lower"] >= v[j] for k, v in ROBUST.items())
            and records["tolerance"][name]["weak"]["ceiling"] <= (0.7986, 0.7996)[j],
            "power claims",
        )
        for value in [case["baseline"], *power.values()]:
            require(
                value["arithmetic"]["tv"] < 4e-6
                and [k["count"] for k in value["checks"]] == [600, 780]
                and 0 < value["lower"] < 1,
                "conditional checks",
            )
        out.append([lo, hi, power["0.4"]["lower"], uncertain["0.4"]["lower"]])
    return out


def envelope(result):
    for k in ("certificate", "independent"):
        row = result[k]
        require(0.12608 <= row["lower"] <= row["upper"] <= 0.12612, "variance interval")
    require(
        result["independent"]["checked_blocks"] == 2742
        and abs(result["independent"]["cost"] - result["certificate"]["objective"])
        < 1e-8,
        "direct price",
    )


def whole(response):
    require(
        response["guaranteed"] >= 0.80004
        and response["upper"]["dual"] <= 0.79989
        and len(response["vertices"]) == 4
        and min(v["lower"] for v in response["vertices"]) == response["guaranteed"]
        and sum(v["contacts"] for v in response["contacts"]) == 5520
        and all(
            [x["active"] for x in v["checks"]] == [518, 446]
            for v in response["vertices"]
        )
        and response["interpolation"]["allowance"] < 1.0e-7,
        "unknown response",
    )


def smooth_endpoints(power):
    # For a noiseless reading the extra four orthogonalities on actual
    # admissible rivals must hold in addition to the limiting ones.
    require(power["certified_rank_floor"] >= 13, "rotation dimension")
    for key, upper, goal in zip(
        NAMES, (0.795116, 0.798358), (0.7952, 0.7984), strict=True
    ):
        rec = power[key]["ceiling"]
        require(
            len(rec["weights"]) == 2
            and min(rec["weights"]) > 0
            and sum(rec["weights"]) < 3
            and rec["dual"] < upper
            and upper + 3 * 0.000004 < goal,
            "smooth endpoint allowance",
        )


def check(groups):
    require(
        set(groups)
        == set(
            "geometry prediction matrices power obstruction tolerance specific price hull diagnostic minimum arithmetic".split()
        ),
        "complete calculation",
    )
    pre = groups["prediction"]
    require(
        not pre["passed"]
        and pre["rank"] == 40
        and pre["n_entries"] == 83220
        and len(pre["frames"]) == 3
        and pre["selection"]["gap"] < 8
        and all(0.0023 < f["errors"]["40"]["relative"] < 0.0028 for f in pre["frames"]),
        "held result",
    )
    m = groups["matrices"]
    require(
        min(m["exact"]["modular_lower"], m["exact"]["second_lower"]) >= 161
        and all(
            m[k]["block"] > 0
            and m[k]["small"] > 0
            and m[k]["wrong_sign"]["relative"] > 0.16
            and m[k]["diagonal_only"]["relative"] > 0.16
            for k in ("precision", "covariance")
        ),
        "two representations",
    )
    limits = groups["obstruction"]
    floor = limits["held"]["c"]["ranks"]["40"]["relative_floor"]
    require(
        floor >= 0.001691
        and min(limits["bipartition"][k]["floor_count"] for k in ("c", "p")) >= 256
        and limits["auxiliary"]["singletons"]["ranks"]["40"]["relative_floor"]
        >= 0.00219,
        "approximation limit",
    )
    envelope(groups["minimum"])
    require(groups["minimum"]["unit"] == 2.53439688029, "contrast normalization")
    arithmetic = groups["arithmetic"]
    require(
        arithmetic["columns"] == 16
        and arithmetic["normal_error"] < 1e-7
        and arithmetic["brightness_norm_below_three"]
        and arithmetic["other_blocks"]
        and arithmetic["weights_below_one_hundred"],
        "profile arithmetic",
    )
    power = groups["power"]
    smooth_endpoints(power)
    require(
        power["status"] == "common orientation"
        and power["certified_rank_floor"] >= 161
        and 0.0808 < power["action"]["fraction"][1] < 0.081
        and power["joint"]["bound"][1][1] >= 0.08097
        and power["least_slack"] > 0.00016,
        "split and alignment",
    )
    prices = groups["price"]
    require(
        set(prices) == {"linear_hd", "linear_both", "step_hd", "step_both"}
        and set(prices) == set(groups["specific"]["tests"]),
        "response roster",
    )
    for entry in prices.values():
        points = entry["levels"]
        (key,) = set(points) - {"0.9", "1.0"}
        require(
            points[key]["local"]["lower"]["lower"] >= 0.80003
            and points[key]["none"]["upper"]["dual"] < 0.79998
            and points["0.9"]["none"]["upper"]["dual"] < 0.79989
            and points["1.0"]["local"]["lower"]["lower"] > 0.8003
            and points["1.0"]["none"]["lower"]["lower"]
            < 0.8
            < points["1.0"]["none"]["upper"]["dual"],
            "redshift price",
        )
    whole(groups["hull"])
    require(
        groups["diagnostic"]["count"] == 35
        and all(
            isfinite(v) and v > 0.8
            for row in groups["diagnostic"]["estimates"]
            for v in row
        ),
        "cross checks",
    )
    return dict(
        held_values=pre["n_entries"],
        relative_prediction=pre["frames"][-1]["errors"]["40"]["relative"],
        relative_floor=floor,
        minimum_bounds=[0.12608, 0.12612],
        original_and_calibrated=guards(groups),
        redshift_without_and_with=[
            groups["hull"]["upper"]["dual"],
            groups["hull"]["guaranteed"],
        ],
    )
