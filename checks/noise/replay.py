"""An exact four-measurement example, or a full verification with four original inputs."""

import argparse
from fractions import Fraction as F
import json
import os
from pathlib import Path
import sys


def example():
    # The contrast is the difference of two pair averages, divided by two.
    x = [F(1, 2), F(1, 2), -F(1, 2), -F(1, 2)]
    u = [F(1, 2)] * 4
    q = [a / 2 for a in x]
    r = [1, -1, 1, -1]
    c = [
        [int(i == j) + a * b + u[i] * u[j] for j, b in enumerate(x)]
        for i, a in enumerate(x)
    ]

    def variance(w):
        return sum(a * b * c[i][j] for i, a in enumerate(w) for j, b in enumerate(w))

    v = variance(q)
    dual = variance([a * b for a, b in zip(q, r)])
    shared = v - sum(t * t for t in q)
    if shared != v - dual or v != F(1, 2):
        raise ValueError("dual")

    def after(t):
        return v - F(2, 5) * sum(a * b for a, b in zip(q, t)) ** 2

    if after(x) != F(2, 5) or after(u) != v:
        raise ValueError("rotation")
    return dict(
        original=str(v),
        minimum_shared_fraction=str(shared / v),
        aligned_variance=str(after(x)),
        other_variance=str(after(u)),
    )


def full(path, detail):
    for k in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        os.environ[k] = "1"
    import shared
    import reproduce

    loader = shared.bind("loading", "surveys")
    loader.prepare(path)
    data = loader.load()

    def report(name, obj):
        print("Checked", name, file=sys.stderr, flush=True)

    result, groups = reproduce.complete(
        data, shared.formulae, shared.proposal("redshift.json"), report
    )
    return groups if detail else result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--inputs", type=Path, help="original unanchored and acoustic files"
    )
    parser.add_argument(
        "--json", action="store_true", help="full numerical diagnostics"
    )
    opt = parser.parse_args()
    if opt.inputs:
        answer = full(opt.inputs, opt.json)
    else:
        print(
            "Four invented measurements only. Use --inputs for the survey and forecasts.",
            file=sys.stderr,
        )
        answer = example()
    print(json.dumps(answer, sort_keys=True, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
