"""Standard-library replay from the fixed scores and moment bounds."""

from math import asin, exp, expm1, fsum, hypot, log, pi, sin, sqrt, isclose
from .common import require, load
from .distance import ceiling


def agree(a, b, tol=1.0e-9):
    require(isclose(a, b, rel_tol=tol, abs_tol=tol), f"{a} differs from {b}")


def lost_fraction(ratio):
    """Ideal untruncated wide population, at known mass, before angular measurement."""
    require(1 <= ratio <= 2, "clock")
    q = (ratio**2 - 1) / (0.9 * (ratio**2 + 1))
    return 2 / pi * (asin(q) + q * sqrt(1 - q * q))


def term(row, rec, side):
    """Upper sum on the stated grid at the reported tilt."""
    n = rec["n"]
    R = row["width"]
    tau = rec["tau"]
    agree(tau, 0.75 * R)
    j = rec["indices"][side]
    t = row["tilts"][j]
    v = row["v"][j]
    M = row["M"][j]
    length = 4096
    require(t > 0 and 0 <= v <= R**2 / 4 and M > 0, "direction")

    def integral(variance):
        def f(i):
            x = pi * i / (length * R)
            return exp(
                -0.5 * (tau * x) ** 2 - 2 * n * variance * (sin(x * R / 2) / R) ** 2
            ) / hypot(x, t)

        q = (tau * pi / R) ** 2
        return (
            fsum(f(i) for i in range(length)) / (length * R)
            + exp(-q / 2) / (pi * q)
            + 2.0e-8
        )

    method = rec["method"][side]
    if method == 0:
        bound = n * log(M) + log(min(1.0, integral(v)))
    else:
        B = row["joint"]["upper"][method - 1][j]
        beta = row["joint"]["theta"][method - 1]
        c2 = row["absolute_mean"][j] ** 2
        require(0 < beta and beta * (R * R / 4 + c2) < 1, "positive slope")
        endpoint = max(v, min((1 - B / M) / beta - c2, R * R / 4))
        bound = max(
            n * log(min(M, B / (1 - beta * (w + c2)))) + log(integral(w))
            for w in [v, endpoint]
        )
    return bound + 0.5 * (tau * t) ** 2 + (2 * side - 1) * t * rec["threshold"] + 2.0e-8


def assert_bound(row):
    counter = 0
    for record in row["at"] + row["costs"]:
        if "n" not in record:
            require(record["status"].startswith("no sufficient"), "unclassified")
            continue
        left, right = [term(r, record, i) for i, r in enumerate(row["rows"])]
        agree(exp(left) + 2e-8, record["false_alarm"])
        agree(max(0.0, -expm1(min(0.0, right)) - 2e-8), record["power"])
        require(exp(left) + 2e-8 <= record["size"], "size")
        if record in row["costs"]:
            require(record["power"] >= 0.8, "sufficient price")
        counter += 1
    return counter


def projected(r):
    a, b = r["arms"]
    require(a["arm"] == 0 and b["arm"] == 1, "signs")
    for u in (a, b):
        require(
            u["cap"] <= 0.20 and sum(u["counts"]) == u["n"] == sum(u["types"]),
            "mixture",
        )
        agree(
            1
            - u["types"][0] / u["n"]
            + sqrt(log(1e4) / (2 * u["n"]))
            + 3e-8 / 0.97
            + 1e-8,
            u["cap"],
        )
    p = [v / a["n"] for v in a["counts"]]
    q = [v / b["n"] for v in b["counts"]]
    loss = fsum((x - y) ** 2 / (x + y) for x, y in zip(p, q) if x + y) / 2
    agree(loss, r["price"]["empirical"])
    t = [log(1e4) / s["n"] for s in (a, b)]
    c = 3 * sum(map(sqrt, t))
    root = (c + sqrt(c * c + 4 * (loss + 4 * sum(t) / 3 + 1e-8))) / 2
    f = r["instrument"]
    h = 0.006 / f["normalized"]
    z = 2.25 * h * h
    bias = sqrt(3 / 32 * h**4 * exp(z) * (2 + 4 * z + z * z))
    agree(bias, f["reconstruction"])
    cost = bias + sqrt(3e-8 / 0.97) + sqrt(f["overflow"]) + 1e-8
    bound = ceiling(0.8 * (root + 2 * cost) ** 2, 800)
    agree(bound, r["price"]["ceiling_800"])
    return bound


def geometry_check(d):
    p = d["states"]
    gap = lost_fraction(1.15)
    agree(gap, p["gap"])
    agree(1 - gap, p["integral"]["full"])
    for w in p["measurements"].values():
        common = (
            (1 - gap - p["loss_upper"] - p["edge"]) * (1 - w["raw_tv"]) - 1.0e-12
        ) / (1 - p["loss_upper"] + p["edge"] + 1e-12)
        agree(common, w["common"])
        require(common > 0.8025, "overlap")
        agree(0.01 + 800 * w["conditional_tv"], w["power_800"])
        require(w["power_800"] < 0.0100032, "missing positions")
    rates = p["ideal"]["pricing"]
    require(
        rates[0]["completion"] == 0.8 and rates[3]["completion"] == 0.875,
        "snapshot timing",
    )
    return 1 - gap


def check():
    prices = load("prices")
    d = load("evidence")
    rules = load("rules")
    config = load("settings")
    require(
        config["clocks"] == [1.0, 1.15] and len(prices["single"]) == 5, "assignment"
    )
    count = 0
    out = {}
    for name in ("long", "short"):
        require(
            prices[name].keys() == rules["scores"][name].keys()
            and len(prices[name]) == 10,
            "all rules",
        )
        for key, row in prices[name].items():
            s = rules["scores"][name][key]
            for side in row["rows"]:
                agree(max(s) - min(s), side["width"])
            count += assert_bound(row)
        cap = projected(d[name]["projection"])
        floor = prices[name]["profile"]["at"][0]["power"]
        require(cap < 0.8 < floor, "opposite sides")
        out[name] = [cap, floor]
    for row in prices["single"].values():
        count += assert_bound(row)
    snapshot = geometry_check(d)
    trial = d["held"]
    agree(
        trial["score"] + trial["dither"] * prices["short"]["profile"]["at"][0]["tau"],
        trial["statistic"],
    )
    require(
        trial["decision"] == (trial["statistic"] >= trial["threshold"]), "prediction"
    )
    require(d["single"]["failure"][1]["lower"] > 0.45, "wrong component")
    require(
        len(d["transfer"]) == 2 and all(len(t["rows"]) == 24 for t in d["transfer"]),
        "lost settings",
    )
    return dict(
        checked=count, projection_upper_and_fit_lower=out, state_overlap=snapshot
    )
