"""Regenerate the static chart from the public derived table."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from replay import read_table, classify

INK = "#172B3B"
MUTED = "#425B69"
GRID = "#D6E0DF"
BLUE = "#0064A2"
ORANGE = "#AD4C07"
GREEN = "#006D56"
RED = "#9D3053"


def figure(dest):
    rows = [v for v in read_table() if v["phase"] == "late" and classify(v) == "near"]
    fig = plt.figure(figsize=(13, 8), facecolor="white")
    fig.text(0.036, 0.931, "When the two stars line up again", fontsize=24, weight="bold", color=INK)
    fig.text(
        0.036,
        0.882,
        "Eleven later Gaia visits in nine scan groups. Each row shows a projected separation of 95 mas or less.",
        fontsize=13,
        color=MUTED,
    )
    left = fig.add_axes([0.253, 0.185, 0.316, 0.54])
    right = fig.add_axes([0.657, 0.185, 0.292, 0.54])
    ypos = [11, 10, 9, 8, 7, 5, 4, 3, 2, 1, 0]
    left.set_xlim(-46, 37)
    left.set_xticks([-40, -20, 0, 20])
    right.set_xlim(0.50, 2.45)
    right.set_xticks([0.5, 1, 1.5, 2])
    for ax, title, zero in (
        (left, "Along-scan offset  ·  mas", 0),
        (right, "Charge relative to baseline", 1),
    ):
        ax.set_ylim(-0.7, 11.7)
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", c=GRID, linewidth=0.7)
        ax.tick_params(axis="x", labelsize=11, labelcolor=MUTED, length=0, pad=8)
        ax.set_axisbelow(True)
        ax.axvline(zero, color="#778D94", lw=1.4)
        ax.set_title(title, loc="left", fontsize=14, color=INK, weight="bold", pad=46)
        for y in ypos:
            ax.axhline(y, color="#EEF1EF", lw=0.95, zorder=0)
    for i, (label, xc) in enumerate((("Event", 0.036), ("Day", 0.126), ("G flux", 0.19))):
        fig.text(xc, 0.757, label, color=MUTED, fontsize=11, weight="bold")
    for i, (z, y) in enumerate(zip(rows, ypos)):
        level = 0.185 + 0.54 * (y + 0.7) / 12.4
        if i in (0, 5):
            fig.text(0.036, level, "#" + z["event"], fontsize=13, va="center", weight="bold", color=INK)
        lab = "—" if z["g_ratio"] is None else f"{z['g_ratio']:.2f}×"
        fig.text(0.126, level, f"{z['day']:.2f}", va="center", ha="center", fontsize=11, color=MUTED)
        fig.text(0.205, level, lab, va="center", ha="center", fontsize=11, color=MUTED)
        p, r = z["prediction"], z["residual"]
        left.plot([p, r], [y + 0.13, y - 0.13], lw=1.8, color="#A6B4B9")
        left.scatter(p, y + 0.13, s=75, marker="|", linewidths=3, c=ORANGE, zorder=4)
        left.scatter(r, y - 0.13, s=43, marker="o", edgecolors="white", linewidths=0.6, c=BLUE, zorder=5)
        a, b = z["af_ratio"], z["sm_ratio"]
        right.plot([a, b], [y, y], lw=1.65, color="#9FAFB4")
        right.scatter(a, y, s=50, c=GREEN, zorder=5)
        right.scatter(b, y, s=43, c=RED, marker="D", zorder=4)

    def key(ax, marks):
        handles = [
            Line2D(
                [],
                [],
                lw=0,
                color=color,
                marker=shape,
                ms=9 if shape == "|" else 7,
                markeredgewidth=3 if shape == "|" else 0.8,
                label=label,
            )
            for label, color, shape in marks
        ]
        ax.legend(
            handles=handles,
            frameon=False,
            ncol=2,
            loc="lower left",
            bbox_to_anchor=(-0.025, 1.005),
            handletextpad=0.35,
            columnspacing=1.2,
            borderaxespad=0,
            fontsize=11,
            labelcolor=MUTED,
        )

    key(left, [("Neighbour prediction", ORANGE, "|"), ("Observed", BLUE, "o")])
    key(right, [("Astrometric field", GREEN, "o"), ("Sky Mapper", RED, "D")])
    fig.text(
        0.036,
        0.079,
        "Day = BJD (TCB) − 2,455,197.5. A dash means no usable G measurement for this source and transit.",
        fontsize=11,
        color=MUTED,
    )
    fig.text(
        0.036,
        0.04,
        "Charge ratios use different apertures and are uncalibrated. Derived from ESA/Gaia/DPAC, Gaia DR4.",
        fontsize=11,
        color=MUTED,
    )
    fig.savefig(dest, dpi=165, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    figure(Path(sys.argv[1] if len(sys.argv) > 1 else "alignment.png"))
