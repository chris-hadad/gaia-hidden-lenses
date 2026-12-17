"""Support for a centered score against the rising family."""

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


def separate(t, m, q, w, s, first=0.0, initial=None, floor=None):
    pts, rad, i, mid, atoms = geometry(t.z, first)
    # Corresponding transformed comparison on every subcell and acoustic height.
    nq = np.searchsorted(t.nodes, pts) + np.searchsorted(BAO, pts) + rad.astype(int)
    c = 0.31 / m
    levels = c * q[nq] + (c - 1) * 0.00009 * (1 + mid) ** 4
    # Use a rounded reference to limit the number of level intervals.
    levels = np.round(levels, 5)
    if initial is not None:
        levels[0] = initial
    if floor is not None:
        levels = np.maximum(levels, floor)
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


def first_cell(q, A, B, atoms, lo, hi, budget=300):
    """Bound with the first effective level in [lo,hi]. Both endpoints are order constraints."""
    heap = []

    def add(lft, rgt, k):
        left, dl = atoms([lft])
        right, dr = atoms([rgt])
        growth = dl[:k] * (B[:k] / right[:k] - A[:k])
        removals = dr[k:] * (A[k:] - B[k:] / left[k:])
        # First atom is certainly low above its upper endpoint. No level lies below lo.
        if lft >= hi:
            require(k >= 1, "sorted bins")
            growth = growth[1:]
        plus = np.cumsum(growth[::-1]).max(initial=0)
        minus = np.cumsum(removals).max(initial=0) * ((0.28 + rgt) / (0.28 + lft)) ** 2
        slack = max(plus, minus)
        heapq.heappush(
            heap, (-abs((rgt - lft) * slack), lft, rgt, k, (rgt - lft) * slack)
        )

    require(q[0] >= lo and q[0] <= hi, "reference first")
    points = np.unique(np.r_[lo, q, hi, 5.0])
    for a, b in zip(points[:-1], points[1:]):
        add(a, b, np.searchsorted(q, a, side="right"))
    while len(heap) < budget:
        _, a, b, k, _ = heapq.heappop(heap)
        c = (a + b) / 2
        add(a, c, k)
        add(c, b, k)
    return sum(x[-1] for x in heap), len(heap)
