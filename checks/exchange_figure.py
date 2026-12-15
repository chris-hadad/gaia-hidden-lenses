"""Draw a synthetic teaching example. All plotted points come from the two-star formula."""

import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter

from exchange import copy, prices

INK = "#102F40"
MUTED = "#48626E"
LINE = "#D9E3E4"
SEA = "#006D65"
RUST = "#B04722"


def draw(path):
    fig = plt.figure(figsize=(13.5, 7.45), facecolor="white")

    def note(x, y, label, size=13, **style):
        fig.text(x, y, label, fontsize=size, color=style.pop("color", INK), va="center", **style)

    note(0.045, 0.931, "Two straight paths can draw a lens curve", 24, weight="bold")
    note(
        0.045,
        0.868,
        "Model example    /    4 mas Einstein radius    /    Impact 0.5    /    Star separation at most 25 mas",
        13,
        color=MUTED,
    )
    note(0.045, 0.768, "1    Where the light falls", 16, weight="bold")
    note(0.491, 0.768, "2    Star B’s share of the total light", 16, weight="bold")
    left = fig.add_axes([0.055, 0.183, 0.363, 0.512])
    right = fig.add_axes([0.524, 0.183, 0.424, 0.512])
    t = [i / 100 for i in range(-600, 601)]
    cross = [copy(a) for a in t]
    peak = [copy(a, "peak") for a in t]
    here = copy(1.5)
    left.set_xlim(-12.7, 12.7)
    left.set_ylim(-11.4, 13.1)
    left.set_aspect("equal", adjustable="box")
    left.set_facecolor("#F6F9F9")
    for i, k in enumerate(("left", "right")):
        p, q = cross[0][k], cross[-1][k]
        left.plot([p[0], q[0]], [p[1], q[1]], lw=1.6, ls=(0, (4, 3)), color="#6F8D95")
        dy = math.copysign(1, q[1] - p[1])
        left.annotate(
            "",
            (p[0], q[1]),
            (p[0], q[1] - 2 * dy),
            arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.6, mutation_scale=16),
        )
        left.text(
            p[0],
            p[1] + (-1.2 if i == 0 else 1.1),
            "Star A" if i == 0 else "Star B",
            ha="center",
            va="center",
            fontsize=12,
            color=INK,
            weight="bold",
        )
    xy = list(zip(*(r["measured"] for r in cross)))
    left.plot(*xy, color=SEA, lw=3)
    left.plot(*zip(here["left"], here["right"]), color=RUST, lw=1.25)
    marker = here["measured"]
    left.scatter(*marker, s=92, zorder=6, edgecolor="white", lw=1.25, color=RUST)
    left.annotate(
        "Same centre",
        xy=marker,
        xytext=(0.4, 6),
        ha="center",
        va="center",
        color=RUST,
        weight="bold",
        fontsize=12,
        arrowprops=dict(arrowstyle="-", color=RUST, shrinkA=4, shrinkB=6),
    )
    for k, name, pos in (("left", "first", (-3.05, 0)), ("right", "second", (3.05, 0))):
        r = here[name] / here["total"]
        u, v = here[k]
        left.scatter(u, v, s=760 * r, zorder=5, lw=2, edgecolor="white", facecolor=INK)
        left.text(
            u + pos[0], v + pos[1], f"{100 * r:.1f}%", fontsize=11.5, color=INK, ha="center", va="center"
        )
    left.annotate(
        "Predicted lens path",
        xy=(-1.25, 0.35),
        xytext=(-0.65, -5.2),
        color=SEA,
        ha="center",
        va="center",
        fontsize=11.7,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=SEA, shrinkB=4),
    )
    left.set_xticks([-7.5, 0, 7.5])
    left.set_yticks([])
    left.set_xlabel("Position on the sky (mas)", fontsize=12, color=MUTED, labelpad=9)
    right.set_xlim(-6, 6)
    right.set_ylim(0.25, 0.75)
    right.set_xticks(range(-6, 7, 2))
    right.set_yticks([0.3, 0.4, 0.5, 0.6, 0.7])
    right.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    right.set_axisbelow(True)
    right.grid(axis="y", color=LINE)
    right.axhline(0.5, color=MUTED, lw=0.95, ls="--")
    right.axvline(0, color=LINE, lw=1)
    right.plot(t, [r["fraction"] for r in peak], color=SEA, lw=2.5, ls=(0, (5, 2)))
    right.plot(t, [r["fraction"] for r in cross], color=RUST, lw=3)
    right.scatter([1.5], [here["fraction"]], s=93, color=RUST, edgecolor="white", lw=1.3, zorder=5)
    right.annotate(
        "58.9%",
        xy=(1.5, here["fraction"]),
        xytext=(2.18, 0.635),
        color=RUST,
        fontsize=12,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=RUST, shrinkB=6),
    )
    right.annotate(
        "Largest share at peak",
        xy=(-0.65, copy(-0.65, "peak")["fraction"]),
        xytext=(-5.7, 0.646),
        color=SEA,
        fontsize=11.7,
        weight="bold",
        va="center",
        arrowprops=dict(arrowstyle="-", color=SEA, lw=1.1, shrinkB=5),
    )
    right.annotate(
        "Equal shares at peak",
        xy=(-0.14, copy(-0.14)["fraction"]),
        xytext=(-2.4, 0.315),
        color=RUST,
        fontsize=11.7,
        weight="bold",
        va="center",
        arrowprops=dict(arrowstyle="-", color=RUST, lw=1.1, shrinkB=5),
    )
    for ax in (left, right):
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=11.5, colors=MUTED)
    right.set_xlabel("Time from closest approach (crossing times)", fontsize=12, color=MUTED, labelpad=9)
    even, odd = prices(4, 0.5, 6, 25)
    note(
        0.045,
        0.044,
        f"Both pairs copy the full track. The smaller swing is ±{odd * 100:.2f} percentage points, compared with ±{even * 100:.2f} for the other pair.",
        12.4,
    )
    fig.savefig(path, dpi=160, metadata={"Software": "Python and Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
