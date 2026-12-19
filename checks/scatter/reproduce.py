"""Reproduce every accepted aggregate on one projection, using the paired search."""

import numpy as np
from common import require
from survey import validate_inputs
import algebra
import contrast
import profiles
import tails
import study
import oracle
import dial
import precision_check
import paired_solver
import partial
import rounded
import verdict


def complete(inputs, check):
    data = {}

    def add(key, obj):
        require(key not in data, "duplicate result")
        check(key, obj)
        data[key] = obj

    add("geometry", validate_inputs(inputs))
    ids, g, z, h, p = inputs
    m = len(ids)
    c = algebra.covariance(p)
    for name, v in (("keys", ids), ("ties", np.asarray(z, dtype=object))):
        q, info = contrast.cycle_operator(p, c, v, g)
        bias = profiles.tie_cost(p, z, h, q)
        rank = info["rank"]
        add(
            name,
            dict(
                design=info,
                centering=bias,
                scale=tails.summary(rank),
                exact_frames=study.baseline(m, rank, 0.0),
                bounded_frame_error=study.baseline(m, rank, bias["rounding_upper"]),
            ),
        )
        del q

    x, full, w = contrast.curve(z, g)
    r, b, info = contrast.all_contrasts(p, c, x, full)
    n = len(b)
    add(
        "curve",
        dict(
            design=info,
            likelihood=profiles.published(p, c, x, b),
            scales=tails.summary(n),
            reference_ceiling=tails.summary(m),
            need=[tails.price(s) for s in tails.SD],
        ),
    )
    add("sensitivity", profiles.profile_laws(p, z, h, r, n, b, w, 2500))
    e = data["sensitivity"]["costs"]["curve20_bias1_rounded1"]["energy_upper"]
    add("reach", study.baseline(m, n, e))
    add("stress", study.robustness(n, e))
    add("simulations", study.synthetic_trials(n))
    d, t = paired_solver.solve(p, c, r, n, info["charge"], ids)
    add("trace", t)
    sample = partial.partial_spectra(p, c, r, b, d, n)
    add("splits", dict(attained=sample, limits=partial.consequences(n, t)))
    add(
        "oracle",
        dict(
            copy=oracle.copy_bounds(n, m, t, data["reach"]), full=oracle.full(p, c, d)
        ),
    )
    add("numeric", precision_check.recheck(data))
    add("rounded", rounded.check(n, e, data["reach"]["rounding"]))
    add("dial", dial.grid(n))
    return verdict.check(data), data
