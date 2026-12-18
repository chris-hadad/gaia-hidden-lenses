"""Plot the fixed design's power bounds and the extent of the unobserved path."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from decision import BRACKETS

INK = "#132f3e"
SOFT = "#466271"
GREEN = "#006855"
ORANGE = "#9f4023"
PAPER = "#fbfaf5"
RULE = "#c6d3d1"
BLUE = "#28567a"


def figure(dest):
    if dest.exists():
        raise ValueError("choose a new output path")
    fig = plt.figure(figsize=(11.5, 8.25), facecolor=PAPER)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 1150), ylim=(825, 0))
    ax.axis("off")

    def text(x, y, s, size=13, color=INK, bold=False, align="left"):
        ax.text(
            x,
            y,
            s,
            va="center",
            ha=align,
            fontsize=size,
            color=color,
            fontfamily="DejaVu Sans",
            fontweight="bold" if bold else "normal",
        )

    def rule(y):
        ax.plot([47, 1103], [y, y], color=RULE, lw=1, zorder=0)

    text(48, 40, "COSMIC DISTANCES     /     THE ACOUSTIC ANGLE", 10, GREEN, True)
    text(1100, 40, "Integrated rulers   ·   Release errors", 11, SOFT, align="right")
    text(46, 93, "How much does the angle add?", 26, INK, True)
    text(
        48,
        139,
        "The angle measures a ratio involving the whole distance to last scattering.",
        14,
        SOFT,
    )
    left, right = 48, 1102
    x = left + (right - left) * 5689.6118620745 / 13618.6632345454
    ax.barh(212, x - left, left=left, height=55, color=BLUE)
    ax.barh(212, right - x, left=x, height=55, color="#d9e9e3")
    text(
        (x + left) / 2,
        212,
        "5,690 Mpc through redshift 2.4",
        13,
        "white",
        True,
        "center",
    )
    text(
        (x + right) / 2,
        212,
        "7,929 Mpc beyond the local test",
        14,
        GREEN,
        True,
        "center",
    )
    text(left, 264, "Today", 11, SOFT)
    text(x, 264, "Redshift 2.4", 11, SOFT, align="center")
    text(right, 264, "Last scattering", 11, SOFT, align="right")
    rule(299)
    text(48, 338, "Chance of recognizing the turn", 17, INK, True)
    text(1100, 338, "5% false-alarm limit", 12, SOFT, align="right")
    start, end = 439, 894

    def pos(n):
        return start + (n - 79.4) / 2.8 * (end - start)

    for n in (79.5, 80, 81, 82):
        ax.plot(
            [pos(n)] * 2,
            [397, 664],
            color=SOFT if n == 80 else RULE,
            linestyle="--" if n == 80 else "-",
            lw=1.4 if n == 80 else 0.8,
            zorder=0,
        )
        text(
            pos(n),
            380,
            (str(n) + "% goal" if n == 80 else str(n) + "%"),
            11,
            INK if n == 80 else SOFT,
            n == 80,
            "center",
        )
    a, b, _, d = BRACKETS["integrated-release"]
    data = [
        ("No angular reading", "Both histories free beyond 2.4", a),
        ("Angle included", "Both histories free beyond 2.4", a),
        ("Angle included", "Target specified, rivals free beyond 2.4", b),
        ("Angle included", "Target keeps falling, rivals keep their signs", d),
    ]
    for i, (head, foot, (lo, hi)) in enumerate(data):
        y = 423 + i * 71
        color = GREEN if lo >= 80 else ORANGE
        text(48, y - 11, head, 13, INK, True)
        text(48, y + 14, foot, 11.6, SOFT)
        ax.plot([start, end], [y, y], color=RULE, lw=0.95, zorder=0)
        ax.plot([pos(lo), pos(hi)], [y, y], color=color, lw=7, solid_capstyle="butt")
        for v in (lo, hi):
            ax.plot([pos(v)] * 2, [y - 10, y + 10], color=color, lw=2.2)
        text(1102, y, f"{lo:.2f}–{hi:.2f}%", 14, color, True, "right")
    rule(696)
    text(
        48,
        731,
        "Each bar joins a guaranteed power to a ceiling on what any test can guarantee.",
        13,
        INK,
        True,
    )
    text(
        48,
        766,
        "The first two ranges agree to the precision shown. The distance split uses the specified target.",
        11.8,
        SOFT,
    )
    text(
        48,
        794,
        "Hypothetical Gaussian measurements, fixed sound epochs and a free brightness offset per survey group.",
        11.8,
        SOFT,
    )
    fig.savefig(dest, dpi=176, metadata={"Software": "Cosmic distances"})
    plt.close(fig)


if __name__ == "__main__":
    figure(Path(sys.argv[1]))
