"""Reproduce the survey calibration forecast. No fetching, no observed brightness fit."""

import argparse
import json
import math
import os
from pathlib import Path
from common import HERE, regular, require, PINS

for key in (
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"


def proposal(k):
    return json.loads(regular(HERE / (k + ".json")))


def dual_upper(G, weights):
    # A standalone integration with the standard library. See the numerical note.
    x = G[0][0] + 0.00005
    y = (G[0][1] + G[1][0]) / 2
    z = G[1][1] + 0.00005
    length = math.sqrt(x + z - 2 * y)
    u, v = (x - y) / length, (z - y) / length
    h = math.sqrt(x - u * u)
    a, b = weights
    require(
        min(u, v, h) > 0.3 and max(u, v) < 4 and u + v < 6 and a > 0 and b > 0,
        "integral domain",
    )

    def cdf(t):
        return math.erfc(-t / math.sqrt(2)) / 2

    def f(t):
        g = a * math.exp(u * t - u * u / 2) + b * math.exp(-v * t - v * v / 2)
        cut = h / 2 - math.log(g) / h
        return (
            math.exp(-t * t / 2)
            * (cdf(cut) - g * cdf(cut - h))
            / math.sqrt(2 * math.pi)
        )

    n = 4096
    s = math.fsum(
        (1 if j in (0, n) else (4 if j % 2 else 2)) * f(-7 + 14 * j / n)
        for j in range(n + 1)
    )
    return [
        cdf(math.sqrt(x) - 1.6448536269514727) + 0.00001,
        cdf(math.sqrt(z) - 1.6448536269514727) + 0.00001,
        0.05 * (a + b) + 14 * s / (3 * n) + 0.00001,
    ]


def illustration():
    chosen = proposal("polished")
    cases = {
        key: chosen[key]
        for key in (
            "all",
            "first",
            "means",
            "innovations",
            "diagonal",
            "near",
            "middle",
            "both",
        )
    }
    cases["perfect"] = proposal("extremes")["perfect"]["refit"]
    return {
        name: dual_upper(row["G"], row["joint"]["weights"])
        for name, row in cases.items()
    }


def full(folder):
    import loading
    import geometry
    import independent
    import audit_prices
    import repeat_value
    import census_links
    import stress
    import verdict

    for name in PINS:
        if name != "step-score.json":
            regular(HERE / name)
    loading.prepare(folder)
    data = dict(
        geometry=geometry.audit(),
        upper=independent.run(),
        repeats=repeat_value.run(),
        links=census_links.run(),
    )
    data["prices"] = audit_prices.run(data["links"])
    data["lower"], data["stressed"] = stress.check()
    summary = verdict.certify(data, proposal("choices"))
    for name, v in illustration().items():
        a = data["upper"]["cases"][
            "perfect-refit" if name == "perfect" else "polished-" + name
        ]
        require(
            max(abs(x - y) for x, y in zip(v, a["single"] + [a["joint"]], strict=True))
            < 1.0e-8,
            "example verification",
        )
    return summary, data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--inputs",
        type=Path,
        help="folder with the two acoustic and two unanchored files",
    )
    p.add_argument("--json", action="store_true", help="include the detailed checks")
    opt = p.parse_args()
    if opt.inputs:
        summary, detail = full(opt.inputs)
        result = detail if opt.json else summary
    else:
        result = illustration()
        if not opt.json:
            print(
                "Three ceilings per design using proposed signal geometry only. Supply --inputs to verify it."
            )
            print("Each rival in isolation, then the two-rival bound.")
    print(json.dumps(result, allow_nan=False, sort_keys=True, indent=2))
