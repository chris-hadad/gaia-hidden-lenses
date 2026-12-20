"""Check the finite-sample bounds with standard Python. See README for regeneration."""

from fractions import Fraction
from pathlib import Path
import json
import math
from . import anchor

HERE = Path(__file__).resolve().parent


def data(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def require(ok, what):
    if not ok:
        raise ValueError(what)


def geometry():
    u = 0.19
    angle = 1 + math.sqrt(1 - 0.96**2)
    cost = 0.006314 / (1 + math.sqrt(u)) + 0.00004203 / (2 * angle**2 * u**1.5)
    require(cost < 0.004553 and 1 - cost - 0.00072 > 0.9947, "aperture")
    # Return both edges to their shifted positions.
    lim = math.log(1.5)
    loss = math.log(8001.38 / 8000) + math.log(12000 / 11998.62)
    gain = math.log(8000 / 7998.62) + math.log(12001.38 / 12000)
    require(max(loss, gain) / lim < 0.00072, "window")
    rho = 0.000173
    upper = rho * rho * (5 + 6 / 0.045 + 1.001 * 1.4**2 / (4 * 0.045**2))
    mask = 1.001 * 2.01 * rho * 0.006314 * 2 / (1 + math.sqrt(u)) / 0.279
    require(upper + mask + 1e-6 < 0.00005, "position shift")
    # The signed contribution lost to the upper size cut has a positive
    # coefficient after both the spin and disk-chord averages.
    require((1 - Fraction(9, 10) ** 2) / 2 == Fraction(19, 200), "sign")
    require(
        2 * 0.54 * 1.3225 / 0.6 * (15.66 / (7990 - 15.66)) ** 3 < 1.81e-8,
        "tidal comparison",
    )
    return lim / math.log(12001.38 / 7998.62)


def parents(choice, counts):
    divisor = choice["denominator"]
    require(divisor == 100000 and len(choice["hidden"]) == 2, "weights")
    e = [0, 45, 70, 82, 90]
    birth = []
    for table in choice["hidden"]:
        require(
            len(table) == 84
            and all(
                len(r) == 8
                and all(type(v) is int and v >= 0 for v in r)
                and sum(r) <= divisor // 2
                for r in table
            ),
            "table support",
        )
        mean = Fraction(0)
        for i, r in enumerate(table):
            b = i // 21
            width = 40 if i % 21 in (0, 20) else 20
            mean += Fraction(
                (e[b + 1] ** 2 - e[b] ** 2) * sum(r), 90**2 * divisor * width
            )
        require(mean <= Fraction(1, 5), "original minority")
        birth.append(float(mean))
    n = counts["draws"]
    require(
        n == 2**23 and len(counts["eligible"]) == len(counts["hidden"]) == 2,
        "verification count",
    )
    selected = []
    for mass, h in zip(counts["eligible"], counts["hidden"]):
        require(
            0 <= h <= mass <= n
            and h - 0.2 * mass + math.sqrt(-n * math.log(0.00025) / 2) < 0,
            "geometric minority",
        )
        selected.append(h / mass)
    represented = []
    for i, (k, h) in enumerate(
        zip(counts["reported"], counts["hidden_reported"], strict=True)
    ):
        require(
            0 <= h <= k <= counts["eligible"][i] and h <= counts["hidden"][i],
            "reported totals",
        )
        represented.append(h / k)
    require(
        [round(v * 100, 2) for v in represented] == [16.68, 13.59], "post-cut estimates"
    )
    return birth, selected, represented


def distance(stages):
    settings = [
        (5120, 32768, 0.0, 0.01),
        (32768, 1024, 0.01, 0.07),
        (327680, 128, 0.07, 1.034),
    ]
    total = 0.000003
    require(len(stages) == len(settings), "loss components")
    for s, row in zip(stages, settings):
        n, marks, lo, hi = row
        require((s["count"], s["n"], s["lo"], s["hi"]) == row, "batch sizes")
        require(
            0 <= s["mean"] <= s["maximum"] < 1.034 and 0 <= s["clipped"] <= hi - lo,
            "loss range",
        )
        if s["log_sum"] is None:
            total += hi - lo
        else:
            x = s["clipped"] / (hi - lo)
            y = max(0.0, min(1.0, (s["maximum"] - lo) / (hi - lo)))
            require(y < 1 and s["log_sum"] / n <= -x + 1e-12, "log bound")
            if y:
                require(s["log_sum"] / n >= x * math.log1p(-y) / y - 1e-12, "log check")
            else:
                require(s["log_sum"] == 0 and x == 0, "excess")
            total -= (hi - lo) * math.expm1((math.log(0.001) + s["log_sum"]) / n)
    return (math.sqrt(total / 0.9947) + 1e-6) ** 2


def independent(sample):
    charges = []
    n = 2**23
    require(
        0 < sample["accepted"] <= n and len(sample["counts"]) == 2, "orbital support"
    )
    for k, rows in enumerate(sample["counts"]):
        require(
            len(rows) == 129
            and all(0 <= a and 0 <= b and a + b <= sample["accepted"] for a, b in rows),
            "grid",
        )
        c = [(a + 0.81 * b) / n for a, b in rows]
        if k:
            c = [sample["accepted"] / n - v for v in c]
        add = math.sqrt(math.log(129 / 0.0005) / (2 * n)) + 0.00005
        interp = (0.5 / 128) ** 2 / (16 * 0.045**2)
        charges.append((0.8 * c[0] + 0.2 * (max(c) + interp) + add) / 0.9953)
    return charges[0], 1 - charges[1]


def reference(choice, records):
    cfg = choice["test"]
    require(
        len(cfg["scores"]) == 99 and all(0 <= s <= 1 for s in cfg["scores"]),
        "projection table",
    )
    require(
        len(cfg["dual"]) == 2 and all(0 <= s <= 1 for s in cfg["dual"]), "multipliers"
    )
    n = records["draws"]
    values = records["upper_sums"]
    require(
        n == 2**22 and len(values) == 2 and all(len(r) == 33 for r in values),
        "calibration",
    )
    return [
        [
            (x / n + (1 + lam) * math.sqrt(-math.log(0.00002) / (2 * n)) + 1e-8)
            / (0.9947 * geometry())
            for x in row
        ]
        for row, lam in zip(values, cfg["dual"])
    ]


def check():
    choice = data("choices")
    res = data("results")
    birth, selected, reported = parents(choice, res["occupancy"])
    h2 = distance(res["stages"])
    lo, hi = independent(res["independent"])
    null, alt = anchor.tail(800, 398, lo), anchor.tail(800, 398, hi)
    require(null < 0.00922 and alt > 0.8298, "independent decision")
    cap = anchor.ceiling(h2, 800)
    require(
        h2 < 0.000650 and cap < 0.739 and anchor.ceiling(h2, 500) < 0.578,
        "adverse pair",
    )
    require(
        anchor.ceiling(h2, 964) < 0.8 <= anchor.ceiling(h2, 965), "scope of ceiling"
    )
    nodes = reference(choice, res["reference"])
    rule = anchor.price(160, 450, 152, nodes)
    require(
        rule["false_alarm"] < 0.00972 and rule["including_loss"] > 0.8355,
        "reference price",
    )
    known = [anchor.tail(800, 253, nodes[0][0]), anchor.tail(800, 253, 1 - nodes[1][0])]
    require(known[0] < 0.01 and known[1] > 0.8, "known zero")
    n = res["shift"]["selected"]
    low = res["shift"]["expected_hits"] / n - math.sqrt(-math.log(0.001) / (2 * n))
    shifted = anchor.tail(800, 253, low)
    require(shifted > 0.88, "unmodeled bias")
    stress = data("offsets")
    require(
        stress["ordinary"] == stress["shared"] == 0
        and stress["worlds"] == 2048
        and 0 <= stress["individual"] <= stress["complete"] <= 2048,
        "shift control",
    )
    individual = stress["individual"] / 2048 - math.sqrt(math.log(1000) / 4096)
    require(individual > 0.34, "individual offsets")
    return dict(
        original=birth,
        geometric=selected,
        after_speed_cut=reported,
        independent=[null, alt],
        h2=h2,
        ceiling=cap,
        known=known,
        shifted=shifted,
        individual=individual,
        corrected=rule,
    )
