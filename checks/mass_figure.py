"""Plot the two dimensional mass ambiguity and the six original observations."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from two_masses import TIMES, construct, observe, plane

INK, SEA, RUST, MUTED, GRID = "#102F40", "#006D65", "#B04722", "#456370", "#D9E6E6"


def draw(name):
    model = construct()

    def values(t, i):
        x = observe(t, model)
        z = plane(t)
        return [x[2][i] - z[i], x[3][i] - z[i]]

    grid = [j / 400 for j in range(-600, 601)]
    fig = plt.figure(figsize=(13.6, 7.1), facecolor="white")

    def text(x, y, s, size=12.6, col=INK, **kw):
        fig.text(x, y, s, va="center", fontsize=size, color=col, **kw)

    text(0.047, 0.927, "Two lens masses, six identical positions", 24, weight="bold")
    text(
        0.047,
        0.854,
        "A model example with one unseen companion to the background star in each explanation",
        13.6,
        MUTED,
    )
    for i, label in enumerate(["Eastward offset (mas)", "Northward offset (mas)"]):
        left = 0.089 + 0.476 * i
        text(left, 0.672, label, 13.8, weight="bold")
        ax = fig.add_axes([left, 0.245, 0.381, 0.386])
        ax.set(
            xlim=(-1.49, 1.49),
            xticks=TIMES,
            ylim=[(-0.83, 0.83), (0.16, 1.41)][i],
            yticks=[[-0.6, -0.3, 0, 0.3, 0.6], [0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4]][i],
        )
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=0.9)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=11, colors=MUTED)
        for t in TIMES:
            ax.axvline(t, color=GRID, lw=0.9, ls=(0, (2, 3)))
        for j, color in enumerate((SEA, RUST)):
            ax.plot(
                grid,
                [values(t, i)[j] for t in grid],
                color=color,
                lw=2.65 if not j else 2.25,
                ls="-" if not j else (0, (4, 2.5)),
                solid_capstyle="round",
            )
        ys = [values(t, i)[0] for t in TIMES]
        ax.scatter(TIMES, ys, s=80, fc="white", edgecolor=INK, lw=1.9, zorder=5)
        ax.scatter(TIMES, ys, s=9, c=INK, zorder=6)
        ax.set_xlabel(
            "Time from the middle of the visits (years)", labelpad=9, color=MUTED, fontsize=11.8
        )
    handles = [
        Line2D([0], [0], color=SEA, lw=3),
        Line2D([0], [0], color=RUST, lw=2.5, ls=(0, (4, 2.5))),
        Line2D(
            [0],
            [0],
            marker="o",
            markeredgewidth=1.6,
            linestyle="none",
            markerfacecolor="white",
            color=INK,
            markersize=8,
        ),
    ]
    fig.legend(
        handles,
        ["0.80 solar masses", "0.40 solar masses", "The six visits"],
        frameon=False,
        ncol=3,
        loc="center left",
        bbox_to_anchor=(0.036, 0.76),
        fontsize=12.8,
        labelcolor=INK,
    )
    text(
        0.047,
        0.087,
        "Both coordinates are relative to the same reference path. Between visits the curves separate.",
        12.8,
    )
    text(
        0.047,
        0.038,
        "There are 3,600,000 milliarcseconds (mas) in a degree. The positions here are calculated for two hypothetical stars.",
        11.7,
        MUTED,
    )
    fig.savefig(name, dpi=150, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
