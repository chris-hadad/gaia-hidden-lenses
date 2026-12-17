"""A joint Gaussian test for two lists of necessary inequalities."""

from math import pi
import numpy as np
from scipy.special import ndtr
from common import require


def pdf(x):
    return np.exp(-x * x / 2) / np.sqrt(2 * pi)


def rectangle(x, y, r):
    require(np.max(abs(r)) < 0.70, "correlation recurrence")
    total = 0.0
    a = b = 1.0
    z = v = 0.0
    term = r
    for i in range(1, 101):
        total += term * a * b
        z, a = a, x * a - (i - 1) * z
        v, b = b, y * b - (i - 1) * v
        term = term * r / (i + 1)
    return ndtr(x) * ndtr(y) + pdf(x) * pdf(y) * total


def support(alpha, r):
    # Tangent to the log Gaussian orthant probability. Recheck gradient residual.
    require(np.min(alpha) > 0.01 and np.max(alpha) < 0.5, "tilt")
    s = np.sqrt(1 - r * r)
    x = -1.45 + 0 * alpha
    y = 1.0 + 0 * alpha
    for i in range(9):
        F = rectangle(x, y, r)
        a = (y - r * x) / s
        b = (x - r * y) / s
        px = pdf(x) * ndtr(a)
        py = pdf(y) * ndtr(b)
        c = pdf(x) * pdf(a) / s
        g = py - alpha * px
        if i == 8:
            require(
                np.min(px) > 0.02
                and np.max(abs(g)) < 1e-9
                and np.max(abs(F - 0.05)) < 1e-9,
                "contact",
            )
            return -x - alpha * y + 1e-5
        j = c + alpha * (x * px + r * c)
        k = -y * py - r * c - alpha * c
        det = px * k - py * j
        dx = (-(F - 0.05) * k + g * py) / det
        dy = ((F - 0.05) * j - g * px) / det
        x = x + dx
        y = y + dy


def loss(inter, slopes, cond):
    # Integrate convex envelope by chords. Split intercepts for independent upper sums.
    a = np.linspace(-8, 8, 801)
    mass = np.diff(ndtr(a))
    moment = -np.diff(pdf(a))

    def cost(f, g):
        mx = np.maximum(0, np.max(f[:, None] + g[:, None] * a, axis=0))
        return mass @ mx[:-1] + (moment - a[:-1] * mass) @ (np.diff(mx) / 0.02)

    if slopes.shape[1] == 1:
        val = cost(inter, slopes[:, 0])
    else:
        val = min(
            cost(inter * t, slopes[:, 0]) + cost(inter * (1 - t), slopes[:, 1])
            for t in (0.005, 0.015, 0.03, 0.06, 0.1, 0.2, 0.5)
        )
    return val * 0.399 / cond + 1e-8


def joint(C, up, down, charges, alpha=0.10, beta=0.05, verbose=False):
    def norm(x):
        return np.sqrt(np.einsum("...i,...i->...", x @ C, x))

    def corr(x, y):
        return (x @ C @ y) / (norm(x) * norm(y))

    def normalize(rows):
        x, s = rows
        k = np.argmax(s / norm(x))
        n = norm(x[k])
        return x[k] / n, s[k] / n, x / n, s / n

    u, mu, first, one = normalize(up)
    v, nu, second, two = normalize(down)
    a = u - alpha * v
    b = v - beta * u
    k = 1 - alpha * beta

    def cut(x, y, w):
        return norm(x) * support(w * norm(y) / norm(x), corr(x, y))

    h = k * mu + cut(a, b, alpha)
    j = k * nu + cut(b, a, beta)
    cp = (h - alpha * j) / k
    cq = (j - beta * h) / k
    ref = rectangle(-cp / norm(a), -cq / norm(b), corr(a, b))
    groups = []
    lost = []
    for base, other, coef, rows, s, rhs, opposite, idx in (
        (a, b, alpha, first, one, cp, cq, [1, 2]),
        (b, a, beta, second, two, cq, cp, [3]),
    ):
        adjusted = k * rows - coef * other
        threshold = k * s + cut(adjusted, other, coef) - coef * opposite
        groups.append((adjusted, threshold, other, opposite, coef, rows, s))
        slope = base - adjusted
        require(np.max(abs(np.delete(slope, idx, axis=1))) < 1e-12, "rotated span")
        marginal = C[np.ix_(idx, idx)]
        require(not np.any(marginal - np.diag(np.diag(marginal))), "diagonal")
        cv = (C @ base)[idx]
        cond = np.sqrt(norm(base) ** 2 - cv @ np.linalg.solve(marginal, cv))
        lost.append(
            loss(threshold - rhs, slope[:, idx] * np.sqrt(marginal.diagonal()), cond)
        )
    if verbose:
        return (a, b, cp, cq), groups
    return dict(
        margins=[-mu, -nu],
        corr=corr(u, v),
        rotated=corr(a, b),
        base=ref,
        lost=lost,
        cuts=[cp, cq],
        tilt=[alpha, beta],
        guard=charges,
        lower=ref - sum(lost) - sum(charges),
    )
