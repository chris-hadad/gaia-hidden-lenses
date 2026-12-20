"""Regenerate the orbit mixtures, statistical envelopes, depth draw and transfer failures."""

import argparse
import os

# Set the budget before loading the numerical library.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from . import draw, moments, physical, readout, tables
from .common import data, require

CASES = {
    "base": {},
    "centroid": {"line": "centroid"},
    "dim": {"brightness": False},
    "slow-period": {"period": 80.0},
    "absolute-scatter": {"line": "centroid", "zero": 0.10},
    "inner-ellipse": {"inner_e": 0.45},
    "prefer-fast": {"preferential": True},
}


def depth():
    u, g = draw.assignment()
    parent, points = draw.original(u)
    a = draw.observe(u, g, points, parent)
    b = draw.observe(u, g, points, parent, True)
    for k in ("keep", "hit", "release", "slot"):
        require(np.array_equal(a[k], b[k]), "Inconsistent projections")
    require(abs(a["parallax"] - b["parallax"]).max() < 1.0e-10, "Fit of depth")
    result = [
        int(a["use"].sum()),
        int(a["slot"][-1]) + 1,
        int(a["keep"].sum()),
        int(a["hit"].sum()),
    ]
    require(result == [7364, 14545, 635, 124], "Depth forecast")
    print("Depth realization", result, flush=True)


def transfer(scores, answers, short):
    rng = np.random.default_rng(9628621)
    batches = [physical.population(262144, rng) for _ in range(1 if short else 16)]
    expected = data("failures")
    require(expected.keys() == CASES.keys(), "Control inventory")
    for k, args in CASES.items():
        r = physical.records(batches, physical.prior(), 0, **args)
        index = readout.convert(r)
        n = len(r["X"])
        groups = n // 800
        out = {}
        for key in expected[k]["decisions"]:
            total = (
                readout.apply(r, index, key, np.array(scores[key]))[: 800 * groups]
                .reshape(groups, 800)
                .sum(axis=1)
            )
            tau = 0.9 * (max(scores[key]) - min(scores[key]))
            out[key] = int(
                (total + tau * r["noise"][:groups] >= answers[key][0]["cut"]).sum()
            )
        summary = dict(
            eligible=n,
            groups=groups,
            missed=n - int(r["release"].sum()),
            complete=int(r["complete"].sum()),
            decisions=out,
        )
        if not short:
            require(summary == expected[k], "Transfer " + k)
        print("Control", k, summary, flush=True)


def verify_summary(trial, score, table, side, name):
    # Recompute the actual adverse envelope on every eligible type and node.
    r = trial["bounds"][side]
    beta = np.array([r["tilt"]])
    result = moments.certify(
        table, np.asarray(score), 2**24, beta, 5.0e-7, arm=side, rule=name
    )
    for src, key in [
        ("dual", "charge"),
        ("raw", "gross"),
        ("mass", "mass"),
        ("center", "center"),
    ]:
        err = np.max(abs(np.asarray(result[src]) - r[key]))
        require(err < 5.0e-10, "Envelope " + name + " " + key)


def reproduce(short):
    answers = data("forecasts")
    scores = data("scores")
    require(answers.keys() == scores.keys() == tables.GROUPS.keys(), "Score roster")
    depth()
    transfer(scores, answers, short)
    settings = data("settings")["validate"]
    require(
        settings == dict(block=32768, blocks=512, seed=11778311, tail=5.0e-7),
        "Proposal stream",
    )
    bank = tables.tally(settings["seed"], 1 if short else settings["blocks"])
    for name in scores:
        counts = tables.joint(bank, name)
        require(counts.shape[-1] == len(scores[name]), "Cells")
        if not short:
            for trial in answers[name]:
                for side, arm in enumerate(counts):
                    verify_summary(trial, scores[name], arm, side, name)
        print("Checked", name, flush=True)
        del counts
    print(
        "Small control only"
        if short
        else "All nine selected rules and seven transfer controls reproduced"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--spot", action="store_true")
    group.add_argument("--full", action="store_true")
    args = parser.parse_args()
    reproduce(args.spot)
