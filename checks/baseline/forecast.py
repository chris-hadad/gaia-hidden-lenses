"""Reconstruct the one shorter-window prediction."""

import numpy as np
from .common import pack, require, sha
from .response import D, Pair, V
from .original import sample, split_noise, Instrument
from .readback import reconstruct, code, gate
from .profiles import Profile

PARAM = D["held"]


def measure(seed, kind, n, record):
    require(record == (seed == PARAM["seed"]), "reserved stream")
    rng = np.random.default_rng(seed)
    joint = Instrument(kind)
    u = rng.random((13, n))
    noise = split_noise(rng, n, joint)
    dither = rng.normal()
    original, hidden = sample(u, noise, PARAM, kind)
    inverse = reconstruct(u, noise, PARAM, kind)
    gap = abs(original - inverse).max(axis=0)
    require(max(gap) < 5e-8, "opposing fits")
    pair = Pair(kind)
    raw = original * 0.15
    t = np.linalg.norm(raw[:, 4:6], axis=1)
    active = (t >= 8000) & (t <= 12000)
    clean = np.linalg.norm(raw[:, 6:8], axis=1) * 4.74047 * np.sqrt(t) <= 1.5 * V
    a, b = gate(inverse)
    require(np.array_equal(active, a) and np.array_equal(active & clean, a & b), "mask")
    # Each code operates on a physically suppressed packet.
    primary = raw[active].copy()
    primary[~clean[active], 6:] = np.nan
    second = inverse[a].copy()
    second[~b[a], 6:] = np.nan
    summaries = Profile(pair).summarize(primary)
    indices = code(joint, second)
    require(
        np.array_equal(indices, summaries["profile"])
        and np.array_equal(code(joint, second, True), summaries["profile4"]),
        "independent labels",
    )
    labels = np.flatnonzero(active)[:800]
    complete = u[11, labels] < 0.8
    selected = np.where(complete, indices[:800], 1200)
    return (
        dict(
            total=int(active.sum()),
            members=len(labels),
            last=int(labels[-1]) + 1 if labels.size else None,
            hidden=int(hidden[labels].sum()),
            complete=int(complete.sum()),
            censored=int((~clean[labels] & complete).sum()),
            largest_difference=gap.tolist(),
            observations=sha(pack([labels.tolist(), selected.tolist()])),
        ),
        selected,
        dither,
    )
