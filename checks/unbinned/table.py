"""Verify the rising and decreasing tests and combine them by a union bound on misses."""

import json
import numpy as np
from rule import response_vectors, margins
from rising import cover
from audit3 import load_data, all_masks
from common import HERE, regular


def run():
    ids, z, _, p = load_data()
    table = {}
    specs = json.loads(regular(HERE / "score-proposals.json"))
    rising = {
        (kind, metric): cover(kind, metric)
        for kind in ("matter", "shared")
        for metric in ("release", "paper")
    }
    for key, k in all_masks(ids, z).items():
        zz = tuple(np.array(z)[k])
        ref = response_vectors(zz)
        for label, plan in specs.items():
            if plan["sample"] != key:
                continue
            modes = [("matter", "release", 0.0)]
            if (
                key in ("near", "all")
                and plan["form"] == "spline"
                and not plan["noise"]
            ):
                modes += [
                    ("matter", "release", "arbitrary"),
                    ("shared", "release", 0.0),
                    ("matter", "paper", 0.0),
                    ("shared", "paper", 0.0),
                ]
                if key == "all":
                    modes += [
                        ("matter", "release", rho) for rho in [-0.8, -0.2, 0.2, 0.8]
                    ]
            for kind, metric, rho in modes:
                top = rising[kind, metric]
                down = margins(
                    plan, ref, p, k, zz, metric=metric, rho=rho, shared=kind == "shared"
                )
                value = (
                    top["lower"]
                    + max(down["lower"], down["adaptive"] or 0.0)
                    - 1
                    - 1e-5
                )
                tag = f"{label}-{kind}-{metric}-{rho}"
                table[tag] = dict(proposal=label, up=top, down=down, lower=value)

    return table
