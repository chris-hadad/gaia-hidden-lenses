"""Support for a centered score against the rising family."""

import heapq
import numpy as np
from profiles import K, BAO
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
