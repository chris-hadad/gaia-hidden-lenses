"""Verify every reported bound using the supplied synthetic proposals and authenticated noise."""

from analytic import D, require, moments, normal_check
from candles import Law
from response import metric, interpolate, smooth_controls
from bias_limit import critical
from subsets import simple, verify
from one_block import one_block
from mixture import dual
from wedge import test

BRACKETS = (
    "wide",
    "narrow",
    "matter",
    "coupled",
    "known",
    "two_fixed",
    "paper-matter",
    "paper-coupled",
)


def check_case(c):
    require(
        set(c)
        == {
            "f",
            "floor",
            "cal",
            "boost",
            "offset",
            "rho",
            "eps",
            "bias",
            "subset",
            "anchor",
            "response",
            "metric",
            "matter_sd",
            "bgs",
        },
        "experiment keys",
    )
    require(
        all(
            isinstance(c[k], str)
            for k in ("f", "floor", "rho", "eps", "anchor", "matter_sd")
        )
        and D(c["f"]) > 0
        and D(c["matter_sd"]) > 0,
        "decimal choices",
    )


def replay(z, C, data, verbose=True, masks=None):
    def tell(*msg):
        if verbose:
            print(*msg, flush=True)

    moments()
    normal_check()
    require(len(C) == len(z) == 22, "full knot set")
    out = {}
    out["response"] = dict(
        metric=metric(z, C),
        spline=interpolate(z),
        bias=critical(z),
        controls=smooth_controls(),
    )
    out["subsets"] = verify(z, data["roots"], masks)
    out["subsets"]["short"] = simple(z)
    require(
        out["subsets"]["matched"] == 327695
        and out["subsets"]["excluded"] == 3866608
        and out["subsets"]["triples"] == [[1, 2, 22], [1, 3, 22]],
        "mask proof",
    )
    tell("Verified every nonempty subset and both response controls")
    trials = data["rivals"]
    require(len(trials) == 94, "sensitivity roster")
    limits = {}
    for k, rec in trials.items():
        check_case(rec["case"])
        law = Law(z, C, rec["case"])
        require([r["up"] for r in rec["rows"]] == [True, False], "two signs")
        limits[k] = list(map(law.evaluate, rec["rows"]))
    out["limits"] = limits
    tell("Verified", 2 * len(limits), "ordered single-rival distances")
    caps = {}
    for k, rec in data["pairs"].items():
        check_case(rec["case"])
        caps[k] = dual(Law(z, C, rec["case"]), rec["rows"], rec["ls"], rec["n"])
    require(len(caps) == 16, "mixture roster")
    out["ceilings"] = caps
    tell("Verified", len(caps), "two-rival ceilings")
    scores = data["scores"]
    results = {}
    for k, rec in scores.items():
        check_case(rec["case"])
        results[k] = test(Law(z, C, rec["case"]), rec["plan"])
    require(len(results) == 18, "test roster")
    tell("Verified", len(results), "whole-family tests")
    out["guarantees"] = results
    channels = one_block(z, C, scores, data["channel-cases"])
    require(len(channels) == 11, "channel roster")
    out["channels"] = channels
    tell("Verified", len(channels), "single-block changes")
    for k in BRACKETS:
        c = scores[k]["case"]
        require(
            c == data["pairs"][k]["case"]
            and c["offset"]
            and not c["subset"]
            and c["bias"] == "none"
            and D(c["rho"]) == 0
            and D(c["anchor"]) == 0
            and D(c["f"]) == 1
            and c["bgs"]
            and c["response"] == "knot",
            "same experiment",
        )
        bottom = results[k]["lower"]
        top = caps[k]["dual"][1]
        require(D(bottom) <= D(top) and D(top) - D(bottom) < D(".005"), "bracket " + k)
        tell(k, bottom, "to", top)
    for k, v in results.items():
        if k.endswith("-price") or k == "known":
            require(D(v["lower"]) > D(".8"), "sufficient " + k)
    for k, v in caps.items():
        if k.endswith("-limit") or k in ("matter", "coupled", "average-coupled"):
            require(D(v["dual"][1]) < D(".8"), "shortfall " + k)
    for k in ("wide-better-noise", "anchor-limit-4", "anchor-limit-10"):
        require(min(D(r["ceiling"]) for r in limits[k]) < D(".8"), "single exclusion")
    return out
