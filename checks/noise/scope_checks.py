"""Check the ranges needed to transport numerical errors on full fitted differences."""

import numpy as np
from comparison import SCOPES
from common import require
from specific import derivative


def arithmetic(data, mod, prior, proposals, settings):
    sky = mod["prediction"].Sky(data)
    z, h = np.array(data[2], float), np.array(data[3], float)
    y = derivative(z, h)
    shift, beta = sky.prof.apply(y)
    actual = y + sky.x @ beta
    heights = [actual]
    for name in SCOPES:
        src = prior["refined"][name]
        heights.append(sky.assemble(src["pair"], "scaled", "release", src["scope"])[5])
    for item in proposals.values():
        heights.append(sky.assemble(item["pair"], "scaled", "release", "none")[5])
    ans = np.column_stack(heights)
    norm = float(np.max(abs(sky.x.T @ (sky.p @ ans))))
    size = float(np.max(np.sum(ans * (sky.p @ ans), axis=0)))
    weight = float(
        max(
            np.linalg.norm(settings[0][2], axis=0).max(),
            np.linalg.norm(settings[1][2], axis=0).max(),
        )
    )
    require(
        np.max(abs(ans)) < 0.2
        and norm < 1e-7
        and size < 9.0
        and weight < 100.0
        and np.max(abs(sky.p @ actual - shift)) < 1e-8,
        "projection price",
    )
    ap = np.linalg.inv(sky.prec["release"])
    early = sky.full * 1e9
    require(
        min(np.linalg.eigvalsh(ap)) > 0.001
        and np.linalg.norm(ap, np.inf) < 1.0
        and min(np.linalg.eigvalsh(early)) > 1
        and np.linalg.norm(early, np.inf) < 1400,
        "other blocks",
    )
    # Sign checks on these proposals are separate. Count every shift
    # and pair without returning the actual projected arrays.
    require(ans.shape == (2884, 16), "pairs and responses")
    return dict(
        columns=int(ans.shape[1]),
        normal_error=norm,
        brightness_norm_below_three=True,
        other_blocks=True,
        weights_below_one_hundred=True,
    )
