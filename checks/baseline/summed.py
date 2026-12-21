"""One set of independent artificial enrollment rows. Keep all flag counts."""

import numpy as np
from .common import require
from .sky import D

BLOCK = D["validation"]["block_size"]


def selected(table, prob=0.8):
    require(0 < prob <= 1, "completion")
    return np.concatenate(
        [prob * table, (1 - prob) * table.sum(axis=3, keepdims=True)], axis=3
    )


def census(t):
    new = t["new"]
    return dict(
        eligible=new.sum(axis=(1, 3)).tolist(),
        censored=new[:, :, :, 192].sum(axis=1).tolist(),
    )
