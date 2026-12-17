"""Visualize the aggregate count. Tile order is arbitrary and conveys no survey identity."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

PAPER = "#fbfaf5"
INK = "#132f3e"
SOFT = "#49616b"
GREEN = "#026850"
COPPER = "#a13c21"
GOLD = "#885311"


def figure(dest):
    if dest.exists():
        raise ValueError("choose a new output path")
    fig = plt.figure(figsize=(11, 7.25), facecolor=PAPER)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1100)
    ax.set_ylim(725, 0)
    ax.axis("off")

    def label(x, y, s, size=12, color=INK, weight="normal", align="left"):
        ax.text(
            x,
            y,
            s,
            fontsize=size,
            color=color,
            fontfamily="DejaVu Sans",
            fontweight=weight,
            ha=align,
            va="center",
        )

    def rule(y):
        ax.plot([48, 1052], [y, y], color="#cbd5d2", lw=1.0)

    label(48, 44, "COSMIC DISTANCES     /     CALIBRATION", 10, GREEN, "bold")
    label(
        1052, 44, "5% false-alarm limit    ·    80% power goal", 11, SOFT, align="right"
    )
    label(48, 97, "Which calibration is worth adding?", 25, INK, "bold")
    label(
        48,
        141,
        "A forecast for 2,884 supernova measurements from 20 survey groups",
        14,
        SOFT,
    )
    rule(180)
    label(48, 219, "Perfect knowledge within the existing network", 15, INK, "bold")
    label(48, 259, "Repeated candidates link 12 of the 20 groups.", 13)
    label(48, 291, "Knowing all 66 relative levels there still falls short.", 13)
    label(892, 234, "78.92%", 29, COPPER, "bold", "center")
    label(892, 277, "power ceiling", 13, COPPER, "normal", "center")
    rule(333)
    label(48, 377, "One new comparison between groups", 15, INK, "bold")
    label(48, 417, "Of 190 possible pairs, just two can reach the goal", 13)
    label(48, 449, "at 0.072 mag uncertainty. Both connect groups", 13)
    label(48, 481, "that no chain of repeated candidates connects.", 13)
    label(48, 551, "2", 24, GREEN, "bold")
    label(89, 553, "can reach 80%", 12, GREEN, "bold")
    label(315, 551, "188", 24, SOFT, "bold")
    label(396, 553, "cannot", 12, SOFT, "bold")
    for i in range(190):
        left = 647 + (i % 19) * 21
        top = 375 + (i // 19) * 21
        success = i < 2
        p = FancyBboxPatch(
            (left, top),
            15,
            15,
            boxstyle="round,pad=0,rounding_size=2",
            facecolor=GREEN if success else "#d7e0df",
            edgecolor=GREEN if success else "#a1b4b3",
            lw=0.65,
        )
        ax.add_patch(p)
        if success:
            ax.plot(
                [left + 3, left + 6, left + 12],
                [top + 8, top + 11, top + 4],
                color="white",
                lw=1.4,
            )
    rule(613)
    label(
        48,
        652,
        "Each square is a choice of two surveys. Squares are grouped by outcome, with no survey identifiers.",
        11,
        SOFT,
    )
    label(
        48,
        683,
        "Independent calibration error, a fixed 147 Mpc ruler and a separate matter reading. No measured distances fitted.",
        11,
        SOFT,
    )
    fig.savefig(dest, dpi=170, facecolor=PAPER, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    figure(Path(sys.argv[1]))
