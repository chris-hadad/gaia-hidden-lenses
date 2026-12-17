"""Exclude an overlong initial integral by relative brightness plus absolute acoustic leverage."""

import numpy as np
from reference import bao
from profiles import K, MAG


def guard(t, c, stop, floor, end=0.07, metric="release"):
    z = t.z
    low = (z > 0.10) & (z <= stop)
    middle = (z > 0.51 - end) & (z <= 0.51 + end)

    def weights(k):
        s = np.zeros(len(z))
        s[k] = np.ones(k.sum()) / k.sum()
        return s

    u, v = weights(low), weights(middle)
    # For a monotone rising q all earlier effective levels are at most the first level.
    _, d, _ = t.evaluate(np.full(t.n, floor), 0.31)
    A = t.T[1] + (z - 0.51) * t.T[2]
    lower = u @ d - MAG * v[middle] @ np.log(A[middle] / (K * t.t[t.i[middle]]))
    w = MAG * np.array(
        [
            np.sum(v[middle] / A[middle]),
            np.sum((z[middle] - 0.51) * v[middle] / A[middle]),
        ]
    )
    B = np.array(bao.covariance(metric, True), float)
    sd = np.sqrt((u - v) @ c @ (u - v) + w @ B[1:3, 1:3] @ w)
    return lower / sd
