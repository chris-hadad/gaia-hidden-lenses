"""Recreate the artificial surveys. This script needs NumPy. No online inputs."""

from pathlib import Path
import os
import json
import math
import sys

# Set the same one-thread environment for a reproducible standalone run.
os.environ.update(
    OMP_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
)

import numpy as np
import integral
import model
import parents
import visits
import robustness

HERE = Path(__file__).resolve().parent
CASES = [
    (5120, 32768, 0.0, 0.010),
    (32768, 1024, 0.010, 0.070),
    (327680, 128, 0.070, 1.034),
]


def adverse(k, weights, small=False):
    count, n, lo, hi = CASES[k]
    if small:
        count = 5
    cdf = (weights / weights.sum(axis=2, keepdims=True)).cumsum(axis=2)
    rng = np.random.default_rng(41305001 + k)
    loss = np.empty(count)
    for i in range(count):
        loss[i] = integral.batch(rng, n, cdf)[0]
        if not small and (i + 1) % (count // 4) == 0:
            print("Integration", k + 1, i + 1, "of", count, file=sys.stderr)
    model.require(
        np.isfinite(loss).all() and loss.min() >= 0 and loss.max() < 1.034, "mass range"
    )
    kept = np.clip((loss - lo) / (hi - lo), 0.0, 1.0)
    total = None if kept.max() >= 1 else math.fsum(np.log1p(-kept))
    return dict(
        count=count,
        n=n,
        lo=lo,
        hi=hi,
        maximum=float(loss.max()),
        mean=float(loss.mean()),
        clipped=float(kept.mean() * (hi - lo)),
        log_sum=total,
    )


def reference(test, small=False):
    samples = 2 if small else 128
    n = 32768
    rng = np.random.default_rng(5007601)
    costs = np.zeros((2, 328, 17, 33))
    for _ in range(samples):
        obs = visits.moves(rng, n, True, True)
        visits.evaluate(obs, rng.choice([-1.0, 1.0], n), test, costs)
    model.require(costs[:, :, 0].min() >= 0, "all single")
    return dict(draws=samples * n, upper_sums=costs.max(axis=2).sum(axis=1).tolist())


def offset(test, small=False):
    """Ordinary systems only. Make the same +100 m/s mistake on every pair."""
    rng = np.random.default_rng(8800183)
    blocks = 2 if small else 128
    n = 32768
    total = selected = 0
    for _ in range(blocks):
        obs = visits.moves(rng, n, True, True)
        pm, curve, rv_change, rv_mean = obs[7][0]
        r = abs(obs[2])
        ok = obs[1] & (r >= 8000) & (r <= 12000)
        line = rv_mean + obs[9] + 0.10 * rng.choice([-1.0, 1.0], n)
        dz = -12 * rv_change / (8 * model.U)
        sig = np.hypot(
            abs(curve) / (0.0075 * math.sqrt(1.5)), rv_change / (0.03 * math.sqrt(2))
        )
        categories = (sig > 3.5).astype(int) + (sig > 9)
        norm = np.hypot(abs(pm), line)
        proj = abs((pm * curve.conjugate()).real + line * dz) / np.maximum(
            np.hypot(abs(curve), dz), 1e-90
        )
        angle = abs((pm * obs[2].conjugate()).real) / r
        phi = (angle > 0.5 * norm).astype(int) + (angle > math.sqrt(0.75) * norm)
        u = np.where(categories == 0, norm, proj) * np.sqrt(r) / model.V
        code = (
            np.minimum((10 * u).astype(int), np.where(categories == 0, 14, 8)) * 3 + phi
        )
        code += np.where(categories == 0, 0, 45 + 27 * (categories - 1))
        selected += int(ok.sum())
        total += float(test["scores"][code[ok]].sum())
    return dict(selected=selected, expected_hits=total)


def survey(small=False):
    policy = json.loads((HERE / "choices.json").read_bytes())
    test = policy["test"]
    test["scores"] = np.array(test["scores"])
    hidden = np.array(policy["hidden"]) / policy["denominator"]
    weights = np.concatenate((1 - hidden.sum(axis=2, keepdims=True), hidden), axis=2)
    model.require(
        0 <= hidden.min() and weights[:, :, 0].min() >= 0.5 - 1e-12,
        "negative probabilities",
    )
    P = np.array([40.0, 80.0])[:, None]
    q = model.ratio(P, model.J)
    model.require(q.max() < 0.1, "low-ratio support")
    print("Computing the population caps and independent test", file=sys.stderr)
    occupancy = parents.occupancy(weights, 2 if small else 128)
    first = parents.independent(2**16 if small else 2**23)
    print("Computing the calibration grid", file=sys.stderr)
    ref = reference(test, small)
    shift = offset(test, small)
    losses = [adverse(k, weights, small) for k in range(3)]
    return dict(
        occupancy=occupancy,
        independent=first,
        reference=ref,
        shift=shift,
        stages=losses,
    )


def compare(a, b):
    if type(b) is dict:
        model.require(a.keys() == b.keys(), "fields")
        for k in b:
            compare(a[k], b[k])
    elif type(b) is list:
        model.require(len(a) == len(b), "length")
        for x, y in zip(a, b):
            compare(x, y)
    elif type(b) is float:
        model.require(
            math.isclose(a, b, abs_tol=2e-11, rel_tol=2e-11),
            "different numerical summary",
        )
    else:
        model.require(a == b, "different count")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--spot"]:
        result = survey(True)
        print(
            "Small numerical check only",
            result["occupancy"],
            [o["mean"] for o in result["stages"]],
        )
    elif args == ["--full"]:
        compare(survey(), json.loads((HERE / "results.json").read_bytes()))
        compare(robustness.controls(), json.loads((HERE / "offsets.json").read_bytes()))
        print("All six numerical experiments reproduced")
    elif args == ["--json"]:
        print(json.dumps(survey(), indent=2, sort_keys=True, allow_nan=False))
    else:
        raise SystemExit("Choose --spot, --full or --json")
