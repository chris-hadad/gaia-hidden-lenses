"""Exhaust all predefined two-level contrasts without retaining a single survey assignment."""

from itertools import combinations
import json
import numpy as np
from common import HERE, regular, require
from algebra import basis, edges, components
from comparison import inputs, dataset
from pricing import base, best_weights
from independent import ceiling


def cover_pairs(data, taus, records, local_sets=None):
    x = basis(data[3])
    _, j, k = edges(data[4])
    connected = components(x, j, k)
    G, H, beta, _ = base(data, records[0])
    n = len(H)
    indices = list(combinations(range(n), 2))
    V = np.array([np.eye(n)[i] - np.eye(n)[j] for i, j in indices])
    internal = np.array([connected[i] == connected[j] for i, j in indices])
    require(len(V) == 190 and sum(internal) == 66, "graph")
    # Independent candidate verification using an explicit level shift. No formulas assumed exact.
    candidates = [base(data, row) for row in records]
    out = {}
    for tau in taus:
        best = np.ones(len(V))
        weights = []
        err = 0.0
        for G, H, beta, residual in candidates:
            inv = np.linalg.inv(H)
            moves = V @ beta
            scale = tau * tau + np.sum((V @ inv) * V, axis=1)
            inc = moves / np.sqrt(scale[:, None])
            raw = G + inc[:, :, None] * inc[:, None, :]
            lam = best_weights(raw[np.argmax(raw[:, 1, 1])])
            weights.append(lam.tolist())
            for index, v in enumerate(V):
                diff = -np.linalg.solve(
                    H + np.outer(v, v) / tau**2, np.outer(v, v @ beta) / tau**2
                )
                reading = v @ (beta + diff) / tau
                direct = G + diff.T @ H @ diff + np.outer(reading, reading)
                require(np.linalg.norm(diff) < 1.0 and residual < 1e-7, "price range")
                err = max(err, float(abs(direct - raw[index]).max()))
                best[index] = min(best[index], ceiling(direct, lam)[0])
        require(err < 1e-8, "link identity")
        if local_sets is not None and tau in (0.072, 0.080):
            local_sets[tau] = frozenset(indices[i] for i in np.flatnonzero(best >= 0.8))
        out[str(tau)] = dict(
            weights=weights,
            pairs=len(best),
            unknown=int(sum(best >= 0.8)),
            unknown_inside=int(sum(best[internal] >= 0.8)),
            cap=float(max(best)),
            excluded_ceiling=max(best[best < 0.8]),
            check=err,
        )
    return out


def run(local_sets=None):
    raw = inputs()
    data = dataset(raw, np.ones(len(raw[0]), bool))
    a = json.loads(regular(HERE / "polished.json"))["all"]
    b = json.loads(regular(HERE / "priced.json"))
    supplement = json.loads(regular(HERE / "supplement.json"))
    return cover_pairs(
        data,
        [0.070, 0.071, 0.072, 0.0721, 0.073, 0.075, 0.079, 0.080],
        [a, b["link-0.076"], b["link-0.08"], *supplement],
        local_sets,
    )
