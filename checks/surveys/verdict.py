"""Claim thresholds for the checked designs. All probabilities rounded outward."""

from common import require


def pair_floor(value):
    require(value >= 0.800135, "published pair guarantee")


def certify(result, choices):
    geo = result["geometry"]
    upper = result["upper"]["cases"]
    lower = result["lower"]
    prices = result["prices"]
    links = result["links"]
    stress = result["stressed"]
    rep = result["repeats"]
    a = geo["cuts"]["all"]
    g = a["graph"]
    require(
        geo["n"] == 2884
        and geo["certified_ranks"] == [20, 20]
        and a["z"] == 2647
        and a["groups"] == 20
        and a["shape_rank"] == 2643
        and a["crossing"] == 4
        and a["step_and_group_rank"] == 21
        and g["keys"] == 2742
        and g["connected_sizes"] == [12] + [1] * 8
        and g["rank"] == 11
        and g["pair_rank"] == 142
        and g["pairs"] == 175
        and g["repeated"] == g["cross_keys"] == 111
        and g["finite"] == 66
        and g["unidentified"] == 124
        and g["same_group_pairs"] == 0
        and 0.03342 < g["sd_range"][0] < 0.03344
        and 0.32435 < g["sd_range"][1] < 0.32437
        and not geo["old"]["all_cancel"]
        and geo["old"]["rank"] == 3,
        "membership, estimability or previous contrasts",
    )
    require(
        rep["positions"]["direct"] == 23
        and rep["positions"]["overlap_separate"] == 50
        and rep["positions"]["redshift_span"] == 116
        and rep["max_error"] < 1e-7,
        "repeat decomposition",
    )
    caps = {
        "polished-all": 0.780689,
        "polished-first": 0.7764,
        "polished-means": 0.7778,
        "polished-innovations": 0.7735,
        "perfect-refit": 0.789112,
        "unrepeated-refit": 0.7718,
        "without-link-refit": 0.7774,
        "polished-near": 0.7635,
        "polished-middle": 0.6289,
        "polished-low": 0.7774,
        "polished-both": 0.7019,
        "polished-diagonal": 0.8077,
        "polished-paper": 0.7853,
        "polished-shared-release": 0.7952,
        "polished-shared-paper": 0.799,
        "polished-noise--0.8": 0.7831,
        "polished-noise--0.2": 0.7792,
        "polished-noise-0.2": 0.7836,
        "polished-noise-0.8": 0.8079,
        "joint-step": 0.825,
    }
    for k, v in caps.items():
        require(upper[k]["joint"] < v, "upper bound " + k)
    require(
        upper["none-0.28"]["single"][0] < 0.1221
        and upper["none-0.288"]["single"][0] < 0.3752,
        "missing matter reading",
    )
    floors = {
        "all": 0.778107,
        "diagonal": 0.8007,
        "first": 0.7737,
        "near": 0.7608,
        "middle": 0.6104,
        "unrepeated": 0.7691,
    }

    def achieved(name, label="free"):
        return lower[name]["rows"][label]["rule"]["lower"]

    for name, bound in floors.items():
        plan = choices[name]["rows"]["free"]
        require(
            plan["eps"] == plan["price"] == 0.0
            and not plan["pair"]
            and achieved(name) > bound,
            "free test " + name,
        )
    for key, goal in {
        "bias-0.004": 0.9191,
        "bias-0.01": 0.8158,
        "bias-0.0107": 0.8006,
        "pair-0.05": 0.8153,
        "pair-0.07": 0.8016,
        "pair-0.072": 0.80013,
        "other-0.072": 0.80013,
        "pair-0.073": 0.8001,
        "weighted-0.074": 0.8005,
        "weighted-0.075": 0.8,
    }.items():
        spec = choices["all"]["rows"][key]
        type_, t = key.split("-")
        require(
            spec["eps"] == (float(t) if type_ == "bias" else 0.0)
            and spec["price"] == (0.0 if type_ == "bias" else float(t))
            and spec["pair"] == (type_ in ("pair", "other"))
            and achieved("all", key) > goal,
            "link or box " + key,
        )
    for label in ("pair-0.072", "other-0.072"):
        pair_floor(achieved("all", label))
    require(
        all(prices["census"][k]["sets_agree"] for k in ("0.072", "0.08"))
        and links["0.072"]["pairs"] == 190
        and links["0.072"]["unknown"] == 2
        and links["0.072"]["excluded_ceiling"] < 0.799900
        and links["0.08"]["unknown"] == 0
        and links["0.08"]["cap"] < 0.799850
        and prices["census"]["0.072"]["not_excluded"] == 2
        and prices["census"]["0.08"]["excluded"] == 190
        and prices["augmented_solves"] == 1900,
        "pair count",
    )
    require(
        prices["checked"]["link-0.082"]["upper"] < 0.7998
        and prices["refinement"]["upper"] < 0.7998
        and prices["checked"]["bias-0.01105"]["upper"] < 0.7996
        and prices["checked"]["bias-0.01"]["upper"] < 0.8208,
        "price",
    )
    lines = [r for v in stress["rows"].values() for r in v["cuts"]["checks"]]
    require(
        sum(t["count"] for t in lines) == 20800
        and max(t["max_prob"] for t in lines) < 0.0499998,
        "pressure",
    )
    return dict(
        guarantee=achieved("all"),
        upper=upper["polished-all"]["joint"],
        perfect_repeats_upper=upper["perfect-refit"]["joint"],
        pair_choices=links["0.072"]["pairs"],
        can_reach_80=links["0.072"]["unknown"],
        weakest_of_two=min(
            achieved("all", "pair-0.072"), achieved("all", "other-0.072")
        ),
        largest_other_ceiling=links["0.072"]["excluded_ceiling"],
        signed_010_lower=achieved("all", "bias-0.01"),
        all_080_upper=links["0.08"]["cap"],
    )
