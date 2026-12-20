"""Calculate selected counts over both orbit laws. Only aggregate tables are retained."""

from time import process_time
import numpy as np
from . import orbits as o
from . import summaries as s
from .common import require
from . import single


GROUPS = {
    "sky": ("sky",),
    "solo": ("solo",),
    "late": ("late",),
    "drift": ("centroid",),
    "primary": ("low", "high"),
    "blend": ("dim", "twin"),
    "mixed": o.KINDS,
    "known": ("ref-centroid",),
    "knownblend": ("ref-dim", "ref-twin"),
}
DIMS = (
    {"early": 46, "solo": 480, "late": 720, "sky": 720}
    | {k: 720 for k in o.KINDS}
    | {"ref-" + k: 360 for k in ("centroid", "dim", "twin")}
)


def tally(seed, blocks, size=32768):
    clocks = (1.0, 1.15)
    n, amps = o.NODES, o.AMP
    rng = np.random.default_rng(seed)
    tables = {
        key: np.zeros((len(clocks), len(amps), n, dim), dtype=np.int32)
        for key, dim in DIMS.items()
    }
    starts = process_time()
    for rep in range(blocks):
        draw = o.propose(rng, size, clocks)
        node = draw["node"]
        for idx, amp in enumerate(amps):
            take, observations = o.observe(draw, amp)
            rv = o.lines(draw["k"], amp)
            for side, (record, wide) in enumerate(observations):
                bins = s.packs(record, wide, rv)
                bins["solo"] = single.index(record)
                s.verify(bins, DIMS)
                for key, label in bins.items():
                    dim = DIMS[key]
                    k = (node * dim + label)[take]
                    tables[key][side, idx] += (
                        np.bincount(k, minlength=n * dim)
                        .reshape(n, dim)
                        .astype(np.int32)
                    )
        if (rep + 1) % 32 == 0:
            print(
                "Integrated",
                rep + 1,
                "of",
                blocks,
                "blocks =",
                round(process_time() - starts, 3),
                "CPU s",
                flush=True,
            )
    expected = tables["early"].sum(axis=-1)
    require(
        all(np.array_equal(a.sum(axis=-1), expected) for a in tables.values()),
        "missing cells",
    )
    require(all(np.array_equal(v, expected[0]) for v in expected), "selection drift")
    for group in GROUPS.values():
        require(
            all(
                np.array_equal(tables[key][:, 0], tables[group[0]][:, 0])
                for key in group
            ),
            "ordinary response",
        )
    return tables


def joint(tables, name, completion=0.8):
    """Axis order is clock, node, type, score cell. Ordinary once."""
    group = GROUPS[name]
    early = tables["early"]
    reqs = [(group[0], 0)] + [
        (key, j) for key in group for j in range(1, early.shape[1])
    ]
    dim = DIMS[group[0]]
    table = np.empty((early.shape[0], early.shape[2], len(reqs), DIMS["early"] + dim))
    for idx, (key, j) in enumerate(reqs):
        table[:, :, idx, : DIMS["early"]] = (1 - completion) * early[:, j]
        table[:, :, idx, DIMS["early"] :] = completion * tables[key][:, j]
    return table
