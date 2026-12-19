"""Draw the variance comparison and the two possible decisions at fixed reliability."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt

INK = "#132f3e"
SOFT = "#425d69"
GREEN = "#006851"
RUST = "#9b4021"
LINE = "#c1d1cd"
PAPER = "#fbfaf5"
PAIRS = (("Without the angle", 79.52, 80.17), ("With the angle", 79.84, 80.52))


def draw(dest):
    if dest.exists():
        raise ValueError("choose a new destination")
    fig = plt.figure(figsize=(11.5, 7.9), facecolor=PAPER)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 1150), ylim=(790, 0))
    ax.axis("off")

    def text(x, y, s, size=13, color=INK, bold=False, ha="left"):
        ax.text(
            x,
            y,
            s,
            fontsize=size,
            color=color,
            fontweight="bold" if bold else "normal",
            ha=ha,
            va="center",
            fontfamily="DejaVu Sans",
        )

    def rule(y):
        ax.plot([48, 1102], [y, y], color=LINE, lw=1)

    def bar(y, left, right, color):
        ax.plot([left, right], [y, y], color=color, lw=13, solid_capstyle="butt")

    text(48, 40, "COSMIC DISTANCES     /     SHARED ERRORS", 10, GREEN, True)
    text(1102, 40, "Unite   ·   2,884 measurements", 11, SOFT, False, "right")
    text(46, 94, "How much noise has to be shared?", 25, INK, True)
    text(
        48,
        143,
        "In one brightness comparison, some of the variance must come from errors shared across candidates.",
        13,
        SOFT,
    )
    left, right = 49, 1100

    def scale(p):
        return left + (right - left) * p / 100

    edge = scale(12.61)
    bar(229, left, edge, "#efd8ca")
    bar(229, edge, right, "#b7ddcd")
    ax.plot([edge, edge], [204, 253], color=GREEN, lw=2.4)
    text(edge, 185, "Minimum near 12.61%", 13, GREEN, True)
    text(630, 229, "Larger shares are possible", 12, GREEN, True, "center")
    text(left, 259, "0", 11, SOFT)
    text(right, 259, "100%", 11, SOFT, False, "right")
    xt = scale(8.09)
    ax.plot([xt, xt, xt + 25], [229, 289, 289], lw=1.8, color=RUST)
    ax.scatter([xt], [229], s=65, color=RUST, zorder=3)
    text(xt + 37, 289, "The 40-component fit assigns just 8.09%.", 13, RUST, True)
    rule(335)
    text(47, 382, "Two equally precise readings, two verdicts", 21, INK, True)
    text(
        48,
        426,
        "Chance of recognizing the turn, with false alarms limited to 5% and reliability fixed at 40%.",
        13,
        SOFT,
    )
    text(440, 484, "Other error  ·  ceiling", 12, RUST, True, "center")
    text(941, 484, "Helpful error  ·  guarantee", 12, GREEN, True, "center")

    def pos(x):
        return 690 + 395 * (x - 80)

    for tick in (79, 80, 81):
        ax.plot(
            [pos(tick)] * 2,
            [512, 667],
            color=INK if tick == 80 else LINE,
            ls="--",
            lw=1.15,
        )
        text(
            pos(tick),
            689,
            "80% goal" if tick == 80 else f"{tick}%",
            12,
            INK if tick == 80 else SOFT,
            tick == 80,
            "center",
        )
    for i, (title, lo, hi) in enumerate(PAIRS):
        y = 551 + 82 * i
        text(48, y, title, 14, INK, True)
        ax.plot([pos(lo), pos(hi)], [y, y], color=LINE, lw=1, zorder=0)
        for p, sign, color, ha in ((lo, -1, RUST, "right"), (hi, 1, GREEN, "left")):
            x = pos(p)
            ax.plot([x, x], [y - 13, y + 13], lw=2, color=color)
            ax.annotate(
                "",
                xy=(x + sign * 46, y),
                xytext=(x, y),
                arrowprops=dict(
                    arrowstyle="-|>",
                    lw=2,
                    color=color,
                    shrinkA=0,
                    shrinkB=0,
                    mutation_scale=14,
                ),
            )
            text(x + sign * 56, y - 1, f"{p:.2f}%", 14, color, True, ha)
    rule(722)
    text(
        48,
        757,
        "Forecast with scaled rulers and release errors. The angle assumes a specified turning history.",
        12,
        SOFT,
    )
    fig.savefig(
        dest, dpi=144, facecolor=PAPER, metadata={"Software": "Cosmic distances"}
    )
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
