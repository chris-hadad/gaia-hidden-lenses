"""One finite-state witness and a control bound on all adaptive four-night choices."""

from math import fsum
import numpy as np

from finite_scores import cell, correlate, VALUE, ERROR
from three_orbits import check, DAYS, measurements

ARM = ((-56, -54, -52, -48, -46), (2, 4, -2, 6))
N = 220


def terminal(n):
    grid = np.arange(-n, n + 1)
    return ((grid[:, None] >= 31) | (grid[None, :] >= 26)).astype(np.int64) * VALUE


def probabilities(rows, extra=None, choices=ARM):
    """Backward assessment of one deterministic score policy. Exit from the box is a refusal."""
    g = np.arange(-N, N + 1)
    check(
        tuple(map(len, choices)) == (5, 4)
        and len(set(choices[0] + choices[1])) == 9
        and set(choices[0] + choices[1]).issubset(DAYS),
        "date policy",
    )
    choose_a = g[:, None] >= g[None, :]
    end = terminal(N)
    result = []
    for truth in range(3):
        kernels = {
            day: cell(
                rows[DAYS.index(day)],
                truth,
                False,
                (0.0, 0.0) if extra is None else extra[day][truth],
            )
            for arm in choices
            for day in arm
        }
        # i = number of observations already taken on the first arm. Date one always uses A.
        values = {i: end for i in range(1, 6)}
        for k in range(4, 0, -1):
            prev = {}
            for i in range(1, k + 1):
                x = correlate(values[i + 1], kernels[choices[0][i]])
                y = correlate(values[i], kernels[choices[1][k - i]])
                prev[i] = np.where(choose_a, x, y)
            values = prev
        first = correlate(values[1], kernels[choices[0][0]])
        v = int(first[N, N]) / VALUE
        result.append([v - 5 * ERROR, v + 5 * ERROR])
    return result


def five(rows):
    result = probabilities(rows)
    check(
        result[0][1] < 0.01 and min(z[0] for z in result[1:]) > 0.8,
        "five-night witness",
    )
    return result


def four(rows):
    """A more favorable experiment than any four distinct choices of ground nights."""
    prior, penalty = 0.525, 8.6
    x = np.exp(0.1 * np.arange(-N, N + 1))
    # Downward rounding of both log likelihoods can only lower terminal Bayes loss.
    v = np.minimum(1.0, (prior * x[:, None] + (1 - prior) * x[None, :]) / penalty)
    mat = np.maximum(0, np.floor(v * VALUE).astype(np.int64) - 1)
    kernels = [cell(row, 0, True) for row in rows]
    report = []
    for k in range(1, 5):
        best = np.full_like(mat, VALUE)
        choices = []
        for kernel in kernels:
            current = correlate(mat, kernel)
            best = np.minimum(best, current)
            choices.append(int(current[N, N]))
        mat = best
        loss = int(mat[N, N]) / VALUE - k * ERROR
        ceiling = 1.0 + penalty * (0.01 - loss)
        report.append(dict(n=k, costs=choices, minimum=int(mat[N, N]), ceiling=ceiling))
    check(report[-1]["ceiling"] < 0.8, "four-night upper bound")
    return report


def run():
    rows = measurements()
    check(fsum(row[0] for row in rows) > 0, "empty")
    return dict(five=five(rows), four=four(rows), step=0.1, bound_per_step=ERROR)


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
