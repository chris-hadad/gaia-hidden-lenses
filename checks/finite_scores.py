"""Bounded Gaussian likelihood cells and exact convolutions of integer arrays.

Only NumPy and the Python standard library. Probability mass is represented in
trillionths and value functions in hundred-millionths.
"""

from decimal import Decimal, Inexact, localcontext
from functools import lru_cache
from math import sqrt

import numpy as np

from three_orbits import check

PROB = 10**12
VALUE = 10**8
DIGITS = 21
ERROR = 0.000005
TABLE = np.array([f"{x:03d}" for x in range(1000)], dtype="S3")


@lru_cache(maxsize=1)
def anchors():
    """Normal density and CDF at 0, 1/64, ..., 12 via the density recursion."""
    with localcontext() as ctx:
        ctx.prec = 60
        pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
        step = Decimal(1) / 64
        density = 1 / (2 * pi).sqrt()
        cdf = Decimal(".5")
        ans = []
        for i in range(12 * 64 + 1):
            ans.append((float(density), float(cdf)))
            x = i * step
            a = [density, -x * density]
            for k in range(2, 16):
                a.append((-x * a[-1] - a[-2]) / k)
            cdf += sum(t * step ** (k + 1) / (k + 1) for k, t in enumerate(a))
            density = sum(t * step**k for k, t in enumerate(a))
        return np.array(ans).T.copy()


def normal(x, density=False):
    """A local polynomial with absolute, not relative, accuracy in the tails."""
    z = np.minimum(abs(x), 12.0)
    idx = (64 * z).astype(np.int64)
    a = idx / 64.0
    u = z - a
    d, f = anchors()
    base = d[idx]
    # phi(a+u)/phi(a) has coefficients c_n = (-a*c_(n-1)-c_(n-2))/n.
    previous = np.ones_like(z)
    now = -a
    ans = 1 + u * now / (1 if density else 2)
    power = u
    for k in range(2, 8):
        previous, now = now, (-a * now - previous) / k
        power = power * u
        ans += now * power / (1 if density else k + 1)
    if density:
        return base * ans
    right = f[idx] + base * u * ans
    return np.where(x < 0, 1 - right, right)


def cell(gram, which, down, extra=(0.0, 0.0)):
    """Return a 361 x 361 lattice of log-likelihood increments under one hypothesis."""
    a, b, c = gram
    flip = b > a
    if flip:
        a, b = b, a
    check(
        0.6 <= a <= 4.0
        and 0.00025 <= b <= 4.0
        and c * c <= 0.5 * a * b
        and (a - 0.00025) * (b - 0.00025) > c * c,
        "outside integration bounds",
    )
    r = c / sqrt(a * b)
    conditional = sqrt(1.0 - r * r)
    shift = ((0.0, 0.0), (a, c), (c, b))[3 - which if flip and which else which]
    check(max(map(abs, extra)) <= 0.1, "shift outside calculation")
    shift = (shift[0] + extra[int(flip)], shift[1] + extra[int(not flip)])
    # Four panels per bin. Each has length <= .046 conditional standard deviations.
    edges = (np.arange(-180, 182) - (0 if down else 0.5)) * 0.1
    x = (edges + a / 2 - shift[0]) / sqrt(a)
    y = (edges + b / 2 - shift[1]) / sqrt(b)
    ix = np.flatnonzero((x[:-1] <= 10.0) & (x[1:] >= -10.0))
    iy = np.flatnonzero((y[:-1] <= 10.0) & (y[1:] >= -10.0))
    ye = y[iy[0] : iy[-1] + 2]
    nodes = np.array([-sqrt(0.6), 0.0, sqrt(0.6)]) / 2 + 0.5
    weights = np.array([5.0, 8.0, 5.0]) / 18
    deltax = 0.025 / sqrt(a)
    check(deltax / conditional < 0.046, "panel width")
    arg = x[ix, None] + deltax * (nodes[None, :] + np.arange(4)[:, None]).ravel()
    wt = deltax * np.tile(weights, 4) * normal(arg, density=True)
    prob = np.zeros((361, 361))
    for i in range(0, len(ix), 32):
        j = slice(i, i + 32)
        cond = normal((ye - r * arg[j, :, None]) / conditional)
        zone = np.einsum("ij,ijk->ik", wt[j], np.diff(cond))
        prob[np.ix_(ix[j], iy)] = zone
    check(prob.min() > -2e-13 and abs(prob.sum() - 1) < 5e-8, "probability integrity")
    scaled = np.floor(np.maximum(prob, 0.0) * PROB).astype(np.int64)
    if scaled.sum() > PROB:
        scaled.flat[scaled.argmax()] -= scaled.sum() - PROB
    check(PROB * (1 - 1.0e-6) <= scaled.sum() <= PROB, "probability scale")
    return scaled.T.copy() if flip else scaled


def encode(mat, stride):
    """Nonnegative coefficients in base 10^21, descending row-major order."""
    n, k = mat.shape
    check(
        mat.dtype == np.int64 and 0 <= mat.min() and mat.max() <= PROB and k <= stride,
        "encoding",
    )
    out = np.full((n, stride, DIGITS // 3), b"000", dtype="S3")
    temp = mat
    for block in range(1, 6):
        out[:, :k, -block] = TABLE[temp % 1000]
        temp = temp // 1000
    check(temp.max() == 0, "integer width")
    return Decimal(out.tobytes().decode("ascii"))


def correlate(mat, prob, origin=180):
    """Apply transition, leaving the square at cost zero. Truncate down once."""
    check(
        0 <= mat.min()
        and mat.max() <= VALUE
        and prob.sum() <= PROB
        and prob.shape == (2 * origin + 1, 2 * origin + 1),
        "convolution sizes",
    )
    idx, jdx = np.nonzero(prob)
    kernel = prob[::-1, ::-1]
    top, bottom = 2 * origin - idx.max(), 2 * origin - idx.min()
    left, right = 2 * origin - jdx.max(), 2 * origin - jdx.min()
    cut = kernel[top : bottom + 1, left : right + 1]
    rows = len(mat) + len(cut) - 1
    cols = mat.shape[1] + cut.shape[1] - 1
    length = int(rows * cols * DIGITS)
    with localcontext() as ctx:
        ctx.prec = length + cols * DIGITS + 1
        ctx.Emax = ctx.prec + 100
        ctx.traps[Inexact] = True
        whole = encode(mat, cols) * encode(cut, cols)
        # Two sets of trailing row padding are present, one on each operand.
        text = format(whole, "f").zfill(length + (cols - 1) * DIGITS)
    check(len(text) == length + (cols - 1) * DIGITS, "convolution encoding")
    data = np.frombuffer(text[:length].encode("ascii"), dtype="S21").reshape(rows, cols)
    # Drop the last 12 digits of each coefficient, dividing by PROB.
    data = data.astype("S9").astype(np.int64)
    start, at = origin - top, origin - left
    out = np.zeros_like(mat)
    i, j = max(0, -start), max(0, -at)
    h, w = min(len(mat), rows - start), min(mat.shape[1], cols - at)
    out[i:h, j:w] = data[i + start : h + start, j + at : w + at]
    return out
