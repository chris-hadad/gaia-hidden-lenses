"""Analytic grid for the screening figure. No outcome, row or survey files used."""

from common import require
import selection
import tails


def grid(n):
    table = []
    for i in range(41):
        keep = 1 - i / 1000
        row = dict(
            lost=i,
            naive=0.05 if i == 0 else selection.naive(n, tails.cutoff(n), keep)["size"],
            cases=[],
        )
        for s in tails.SD:
            for mono in (False, True):
                if i == 0:
                    lo = hi = tails.check(n, s)
                else:
                    bounds = selection.best(n, s, keep, 128, mono)
                    lo, hi = bounds["lower"], bounds["upper"]
                require(0.049 <= lo <= hi <= 1 and hi - lo < 0.0002, "dial resolution")
                row["cases"].append([lo, hi])
        table.append(row)
    for i, row in enumerate(table):
        for a in range(4):
            lo, hi = row["cases"][a]
            if i > 0:
                require(hi <= table[i - 1]["cases"][a][1] + 0.0002, "nested classes")
            if a % 2:
                require(row["cases"][a - 1][0] <= hi, "monotone")
        require(i == 0 or row["naive"] >= table[i - 1]["naive"] - 1e-8, "trimming")
    return dict(rank=n, grid=table)
