"""Tabulate responses to each hidden law at fixed validation marks."""

from time import process_time
import numpy as np
from .common import require
from .sky import D, Sky, bank, OPTIONS, NODES, HI, LO
from .cells import SIZES
from .profiles import Profile, DIMS
from .summed import BLOCK


def tally_extra(k, subset, blocks, trace=True):
    rng = np.random.default_rng(D["validation"]["seed"])
    reps = blocks
    sky = Sky(k)
    view = Profile(sky.p)
    dims = SIZES | DIMS
    tabs = {
        key: np.zeros((2, NODES, len(OPTIONS), dims[key]), dtype=np.int32)
        for key in subset
    }
    start = process_time()
    for j in range(reps):
        draw = bank(rng, BLOCK)
        valid, node = draw[:2]
        for col, obs in sky.assign(draw):
            for arm, y in enumerate(obs):
                t = np.hypot(y[:, 4], y[:, 5])
                ok = valid & (t >= LO) & (t <= HI)
                labels = view.summarize(y)
                clean, basic = view.label(y, include_uncut=True)
                labels.update(basic)
                for key, threshold in (
                    ("new", 192),
                    ("across", 32),
                    ("fit", 408),
                    ("without", 408),
                    ("smooth", 840),
                    ("profile", 1056),
                    ("profile4", 1056),
                ):
                    require(
                        np.array_equal(clean, labels[key] < threshold),
                        "suppression",
                    )
                for key, obj in tabs.items():
                    x = labels[key]
                    d = dims[key]
                    require(0 <= x.min() and x.max() < d, "index")
                    count = np.bincount((node * d + x)[ok], minlength=NODES * d)
                    obj[arm, :, col, :] += count.reshape(NODES, d).astype(np.int32)
        if trace and (j + 1) % 16 == 0:
            print(k, j + 1, reps, round(process_time() - start, 3), flush=True)
    counts = tabs[subset[0]].sum(axis=-1)
    for key, table in tabs.items():
        require(np.array_equal(counts, table.sum(axis=-1)), "totals")
    return tabs
