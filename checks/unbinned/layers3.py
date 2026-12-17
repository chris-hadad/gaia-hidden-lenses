"""Support for a step-invariant score against the rising family."""

import heapq
import numpy as np
from profiles import K, MAG, BAO
from trial import grid
from common import require


def geometry(z, first=0.0):
    ends = np.unique(np.r_[z, BAO, grid(), np.arange(1, 94) / 40])
    ends = np.unique(np.r_[ends[ends >= first], first] if first else ends)
    require(ends[-1] == BAO[-1], "last radial")
    pts = np.sort(np.r_[ends, BAO])
    is_rad = np.r_[False, pts[:-1] == pts[1:]]
    irow = np.searchsorted(pts, z)
    left = np.r_[0.0, pts[:-1]]
    x, w = np.polynomial.legendre.leggauss(16)
    mid = (left + pts) * 0.5
    width = pts - left
    xx = 1 + mid[:, None] + width[:, None] * x / 2
    weight = w[None, :] * np.where(is_rad, 1.0, width)[:, None] * K * 0.5
    base = 0.31 * xx**3 + 0.00009 * xx**4

    def atoms(u):
        h = 1 / np.sqrt(base + np.asarray(u).reshape(-1, 1))
        val = (weight * h).sum(axis=1)
        der = 0.5 * (weight * h**3).sum(axis=1)
        return val, der

    return pts, is_rad, irow, mid, atoms


def separate(t, m, q, w, s, first=0.0):
    pts, rad, i, mid, atoms = geometry(t.z, first)
    # Corresponding transformed comparison on every subcell and acoustic height.
    nq = np.searchsorted(t.nodes, pts) + np.searchsorted(BAO, pts) + rad.astype(int)
    c = 0.31 / m
    levels = c * q[nq] + (c - 1) * 0.00009 * (1 + mid) ** 4
    # Use a rounded reference to limit the number of level intervals.
    levels = np.round(levels, 5)
    require(
        np.min(np.diff(levels)) >= 0 and min(levels) > 0 and max(levels) < 5, "shape"
    )
    scale = np.sqrt(c)
    g = atoms(levels)[0]
    y = g * scale
    prefix_integral = np.cumsum(y * (~rad))
    loc = np.searchsorted(pts, BAO)
    H = y[loc + 1]
    obs = np.r_[
        np.cbrt(0.295 * prefix_integral[loc[0]] ** 2 * H[0]),
        np.column_stack([prefix_integral[loc[1:]], H[1:]]).ravel(),
    ]
    ref = w @ obs + s @ (MAG * np.log(prefix_integral[i] / (K * t.t[t.i])))
    logs = np.bincount(i, MAG * s, minlength=len(g))
    logs[loc[0]] += 2 * w[0] * obs[0] / 3
    cost = np.zeros(len(g))
    cost[loc[0] + 1] = -w[0] * obs[0] / 3
    linear = np.zeros(len(g))
    linear[loc[1:] + 1] = w[2::2]
    prefix = np.zeros(len(g))
    prefix[loc[1:]] = w[1::2]
    # Allocate each positive credit only to subsequent debits; range additions by differences.
    stack = []
    alloc = np.zeros(len(g) + 1)
    for j in np.flatnonzero(logs):
        val = logs[j] / prefix_integral[j]
        if val > 0:
            stack.append((j, val))
        else:
            while stack and val < 0:
                a, x = stack.pop()
                amount = min(x, -val)
                val += amount
                if x > amount:
                    stack.append((a, x - amount))
                alloc[a + 1] += amount
                alloc[j + 1] -= amount
            if val < 0:
                alloc[0] -= val
                alloc[j + 1] += val
    for j, v in stack:
        prefix[j] += v
    linear[~rad] += np.cumsum(prefix[::-1])[::-1][~rad]
    cost[~rad] += np.cumsum(alloc[:-1])[~rad] * y[~rad]
    require(cost.min() > -1e-8, "cost")
    return ref, levels, linear * scale, np.maximum(cost, 0), atoms


def gain(q, A, B, atoms, budget=200, tol=1e-5, low=0.0):
    heap = []

    def add(begin, r, k):
        left, dl = atoms([begin])
        right, dr = atoms([r])
        p = dl[:k] * (B[:k] / right[:k] - A[:k])
        n = dr[k:] * (A[k:] - B[k:] / left[k:])
        slack = max(
            np.cumsum(p[::-1]).max(initial=0),
            np.cumsum(n).max(initial=0) * ((0.28 + r) / (0.28 + begin)) ** 2,
        )
        heapq.heappush(heap, (-(r - begin) * slack, begin, r, k))

    unique = np.unique(np.r_[low, q, 5])
    for begin, r in zip(unique[:-1], unique[1:]):
        add(begin, r, np.searchsorted(q, begin, side="right"))
    while len(heap) < budget and -sum(x[0] for x in heap) > tol:
        _, begin, r, k = heapq.heappop(heap)
        v = (begin + r) / 2
        add(begin, v, k)
        add(v, r, k)
    return -sum(v[0] for v in heap), len(heap)
