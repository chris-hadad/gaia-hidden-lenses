"""Redraw the curves from the two likelihood sums in the published table."""

from pathlib import Path
from math import ceil
import sys
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from weights import all_cases, odds

INK = "#102F40"
SEA = "#006D65"
RUST = "#B04722"
GRID = "#D6E4E2"
GREY = "#496571"


def curve(row, p):
    return 100.0 * odds(p, row["ratio"]) * (row["binary"] - row["single"])


def draw(path):
    data = all_cases()
    fig = plt.figure(figsize=(13.8, 7.1), facecolor="white")

    def text(x, y, s, size=12.4, color=INK, **kw):
        fig.text(x, y, s, fontsize=size, color=color, va="center", **kw)

    text(
        0.055,
        0.925,
        "How much does an orbit change the mass estimate?",
        22.7,
        weight="bold",
    )
    text(
        0.055,
        0.86,
        "Change in the probability that the lens is outside 4.352 to 6.528 solar masses, in percentage points.",
        13.1,
        GREY,
    )
    fig.legend(
        [
            Line2D([0], [0], color=SEA, lw=3.5),
            Line2D([0], [0], color=RUST, lw=3.5, ls=(0, (4, 2.3))),
        ],
        ["Periods of 100 to 1,000 days", "Only periods within 1.5% of a year"],
        loc="center left",
        ncol=2,
        bbox_to_anchor=(0.044, 0.775),
        labelcolor=INK,
        fontsize=12.8,
        frameon=False,
    )
    rows = [v for k, v in data.items() if "/outside/" in k]
    top = max(10, 5 * ceil(max(curve(r, 1.0) for r in rows) / 5))
    bottom = min(0, 5 * int(min(curve(r, 1.0) for r in rows) // 5))
    x = [i / 500.0 for i in range(501)]
    for label, title, left in [
        ("physical", "With distance, light and velocity constraints", 0.086),
        ("log", "With broad logarithmic priors", 0.565),
    ]:
        text(left, 0.685, title, 13.5, weight="bold")
        ax = fig.add_axes([left, 0.278, 0.386, 0.362])
        ax.set(
            xlim=[0, 100],
            ylim=[bottom - 0.055 * (top - bottom), top + 0.05 * (top - bottom)],
            xticks=[0, 25, 50, 75, 100],
            xticklabels=["0", "25%", "50%", "75%", "100%"],
            yticks=range(bottom, top + 1, 5),
        )
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=0.9)
        ax.tick_params(length=0, pad=7, labelsize=11.8, colors=GREY)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.axhline(0, color=INK, lw=1.0)
        ax.axhline(5, color=GREY, lw=1.45, ls=(0, (1.3, 2.4)))
        for group, color, style in [
            ("range", SEA, "-"),
            ("annual", RUST, (0, (4, 2.3))),
        ]:
            row = data[label + "/outside/" + group]
            ax.plot(
                [100 * p for p in x],
                [curve(row, p) for p in x],
                color=color,
                lw=3.4,
                ls=style,
            )
            if row["switch"] is not None:
                u = row["switch"]
                a, b = row["interval"]
                if a is not None and b is not None:
                    ax.plot(
                        [100 * a, 100 * b],
                        [5, 5],
                        color=color,
                        lw=1.6,
                        marker="|",
                        markersize=9,
                        markeredgewidth=1.6,
                        zorder=3,
                    )
                ax.plot(
                    100 * u,
                    curve(row, u),
                    marker="o",
                    markersize=7.7,
                    markeredgewidth=1.7,
                    markeredgecolor="white",
                    color=color,
                    zorder=4,
                )
    text(
        0.515,
        0.165,
        "Prior probability of the specified white-dwarf companion",
        13.3,
        ha="center",
        weight="bold",
    )
    text(
        0.055,
        0.097,
        "Dots mark five points. Bars show the crossing range from the two main methods. An extra check leaves more uncertainty.",
        12.1,
    )
    text(
        0.055,
        0.047,
        "The bars exclude population and instrument uncertainty. The starting probability is an assumption, not a measured frequency.",
        11.7,
        GREY,
    )
    fig.savefig(
        path, dpi=144, metadata={"Software": "Conditional binary-source weights"}
    )
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
