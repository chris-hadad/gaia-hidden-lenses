"""Make the two-season figure with the independent synthetic reader."""

from math import hypot
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
from seasons import CASES, YEAR, peak, position, score

INK, MUTED, SEA, RUST, GRID = "#102F40", "#456370", "#006D65", "#AB401B", "#DFE9E8"


def draw(name):
    case = CASES["edge"]
    zero = peak(case, 0)
    fig = plt.figure(figsize=(13.4, 7.4), facecolor="white")

    def text(x, y, s, size=12.4, c=INK, **kw):
        fig.text(x, y, s, fontsize=size, color=c, va="center", **kw)

    text(0.049, 0.938, "What if the closest passage moves by ten months?", 23, weight="bold")
    text(
        0.049,
        0.870,
        "Model example    /    Six two-coordinate visits    /    0.20 mas error per coordinate    /    Five fitted motion terms",
        12.7,
        MUTED,
    )
    text(0.049, 0.774, "1    Two visits become unusable", 15.8, weight="bold")
    text(0.550, 0.774, "2    How much evidence survives?", 15.8, weight="bold")
    text(0.089, 0.705, "Unlensed separation in milliarcseconds (mas)", 11.7, MUTED)
    text(0.605, 0.705, "Chance of detecting the modelled shift", 11.7, MUTED)
    ax = fig.add_axes([0.089, 0.272, 0.389, 0.397])
    bx = fig.add_axes([0.605, 0.272, 0.338, 0.397])
    for box in (ax, bx):
        for spine in box.spines.values():
            spine.set_visible(False)
        box.set_axisbelow(True)
        box.tick_params(length=0, pad=7, labelsize=11.5, colors=MUTED)
    days = range(-100, 411)

    def sep(d, f):
        return hypot(*position(zero + d / YEAR, case, f))

    ax.set(
        xlim=(-102, 410),
        ylim=(109, 280),
        xticks=[-90, 0, 90, 180, 270, 360],
        yticks=[120, 150, 200, 250],
    )
    ax.axhspan(109, 150, color="#FAEAE3")
    ax.grid(axis="y", color=GRID)
    for f, c, style in [(0, MUTED, "--"), (1, SEA, "-")]:
        ax.plot(days, [sep(i, f) for i in days], lw=2.45, color=c, ls=style)
    ax.axhline(150, color=RUST, linewidth=0.9)
    for day in case.dates["nominal"]:
        if day in days:
            missed = sep(day, 1) <= 150
            ax.scatter(
                day,
                sep(day, 1),
                marker="X" if missed else "o",
                s=125 if missed else 62,
                edgecolor="white",
                lw=0.9,
                c=RUST if missed else SEA,
                zorder=4,
            )
    ax.text(
        160, 123, "Too close to separate", fontsize=11.4, ha="center", color=RUST, weight="bold"
    )
    ax.set_xlabel(
        "Days from the earlier predicted closest date", color=MUTED, fontsize=11.8, labelpad=8
    )
    ax.text(154, 247, "Earlier", ha="center", fontsize=11.5, color=MUTED, weight="bold")
    ax.text(154, 185, "Revised", ha="center", fontsize=11.5, color=SEA, weight="bold")
    bx.set(xlim=(0, 1.04), ylim=(-0.55, 1.75), xticks=[0, 0.25, 0.5, 0.75, 1], yticks=[])
    bx.xaxis.set_major_formatter(PercentFormatter(1, 0))
    bx.grid(axis="x", color=GRID)
    for r, k in enumerate(["hedge", "nominal"]):
        label = ["Motion hedge", "Nominal schedule"][r]
        early, late = (score(case, k, x) for x in [0.0, 1.0])
        bx.text(0.002, r + 0.47, label, weight="bold", fontsize=12.9, color=INK)
        for x, y, c, what in [
            (early, r + 0.16, MUTED, "Earlier"),
            (late, r - 0.16, SEA, "Revised"),
        ]:
            p = x["power"]
            bx.barh(y, p, color=c, height=0.232)
            bx.text(-0.025, y, what, fontsize=11.35, ha="right", va="center", color=c)
            bx.text(
                p + 0.018, y, f"{100 * p:.1f}%", va="center", fontsize=11.2, color=c, weight="bold"
            )
    text(
        0.049,
        0.123,
        "Crosses mark two of the six nominal visits. After the revision, only four visits clear the 150 mas limit.",
        12.5,
    )
    text(
        0.049,
        0.067,
        "The hedge keeps five. All plans use the original direction on the surviving dates and a 5% false alarm rate.",
        12.5,
        MUTED,
    )
    fig.savefig(name, dpi=150, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
