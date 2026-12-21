"""Separate audit of the floor guarantee. Work with failure costs and adverse increments."""

from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from scipy.signal import fftconvolve
from crosscheck import demand, observations, law

LISTS = ((-56, -54, -52, -48, -46), (2, 4, -2, 6))


def mix(g, m, n):
    grid, weights = roots_legendre(n)
    return sum(w * law(g, m + 0.05 * t) for t, w in zip(grid, weights, strict=True)) / 2


def adverse(inc, truth):
    x, y = np.where(inc > 0)
    i = x - 180
    j = y - 180
    # 0 uses the actual scores. A and B use minus their own score and the opponent's lead.
    u, v = ((i, j), (-i, j - i), (-j, i - j))[truth]
    side = 721
    return np.bincount(
        (u + 360) * side + v + 360, weights=inc[x, y], minlength=side * side
    ).reshape(side, side)


def price(laws, truth):
    width = 221
    xx, yy = np.indices((width, width)) - 110
    lose = ((xx >= 29) | (yy >= 27), xx > -29, xx > -27)[truth]

    def onward(value, day):
        # Clamp below -110. Count +111 and beyond as certain failure.
        prob = laws[day]
        i, j = np.where(prob > 1e-16)
        x = max(360 - i.min(), i.max() - 360)
        y = max(360 - j.min(), j.max() - 360)
        out = np.ones((width + 2 * x, width + 2 * y))
        out[: width + x, : width + y] = np.pad(value, ((x, 0), (y, 0)), mode="edge")
        kernel = prob[360 - x : 361 + x, 360 - y : 361 + y]
        return fftconvolve(out, kernel[::-1, ::-1], mode="valid")

    @lru_cache(maxsize=None)
    def risk(i, j):
        if i + j == 5:
            return lose.astype(float)
        a = onward(risk(i + 1, j), LISTS[0][i])
        b = onward(risk(i, j + 1), LISTS[1][j])
        delta = (xx - yy, -yy, yy)[truth]
        cost = np.where(delta < 2, b, a)
        if truth == 0:
            cost[:2, 0] = np.maximum(a[:2, 0], b[:2, 0])
        for row in range(width):
            if row:
                cost[row] = np.maximum(cost[row], cost[row - 1])
            cost[row] = np.maximum.accumulate(cost[row])
        return cost

    return float(onward(risk(1, 0), -56)[110, 110])


def run():
    from inputs import dataset
    from floor import rule, integrate

    g, _, _ = dataset()
    nodes = rule()
    data = observations()
    largest = 0.0
    defect = 0.0
    results = []
    for truth in range(3):
        laws = {}
        for t in LISTS[0] + LISTS[1]:
            gram, means = data[t]
            m = means["nominal"][truth]
            avg = mix(gram, m, 26)
            largest = max(largest, float(abs(avg - mix(gram, m, 32)).sum()))
            laws[t] = adverse(avg, truth)
            evidence = integrate(g[t], truth, nodes)
            defect = max(
                defect,
                float(abs(laws[t][540:179:-1, 540:179:-1] - evidence / 10**12).sum()),
            )
        bound = 1 - price(laws, truth)
        print("success", truth, bound, flush=True)
        results.append(bound)
    print("quadrature change", largest, "integer comparison", defect)
    demand(largest < 1.0e-8 and defect < 5.0e-6, "dither integration")
    units = np.array([99011695, 80313875, 80141219]) / 10**8
    demand(max(abs(units - results)) < 4e-6, "success comparison")
    return results


if __name__ == "__main__":
    run()
