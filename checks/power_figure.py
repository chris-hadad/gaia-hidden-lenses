"""Draw the six verified power intervals. The input is a result table, not a covariance."""

from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

INK = "#123444"
SLATE = "#456171"
GRID = "#CBD9DE"
PAPER = "#FFFFFF"
ACCENT = "#006D63"
GOAL = "#A73B20"


def interval(pair):
    a, b = (Decimal(t) * 100 for t in pair)
    fmt = Decimal(".01")
    return f"{a.quantize(fmt, rounding=ROUND_FLOOR)}–{b.quantize(fmt, rounding=ROUND_CEILING)}%"


def figure(path):
    if path.exists():
        raise FileExistsError("Choose a new output file.")
    results = json.loads(
        (Path(__file__).parents[1] / "proposals/candles/figure.json").read_bytes()
    )
    fig = plt.figure(figsize=(13.2, 9.05), facecolor=PAPER)

    def txt(x, y, s, pt=13, color=INK, **kw):
        fig.text(x, y, s, fontsize=pt, color=color, ha="left", va="center", **kw)

    def line(x1, x2, y, c=GRID, width=1):
        fig.add_artist(
            Line2D([x1, x2], [y, y], color=c, lw=width, transform=fig.transFigure)
        )

    txt(0.055, 0.948, "How often could we recognize the turn?", 24, weight="bold")
    txt(
        0.055,
        0.891,
        "Synthetic distances at 22 supernova knots and 7 acoustic redshifts  ·  Maximum false alarm rate 5%",
        13.4,
        SLATE,
    )
    line(0.055, 0.95, 0.849)

    def panel(top, low, high, marks, items, title):
        ypos = [top - 0.075 - 0.071 * i for i in range(len(items))]
        bottom = ypos[-1] - 0.041
        ax = fig.add_axes([0.371, bottom, 0.403, ypos[0] - bottom + 0.042])
        ax.set_xlim(low, high)
        ax.set_ylim(-0.5, len(items) - 0.5)
        ax.set_yticks([])
        ax.set_xticks(marks, [f"{m}%" for m in marks])
        ax.tick_params(axis="x", length=0, pad=7, labelsize=12, colors=SLATE)
        for edge in ax.spines.values():
            edge.set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", lw=0.8, color=GRID, zorder=0)
        ax.axvline(80, c=GOAL, ls=(0, (4, 3)), lw=1.8)
        ax.text(
            80,
            1.075,
            "80% goal",
            ha="center",
            va="bottom",
            fontsize=11.6,
            color=GOAL,
            weight="bold",
            transform=ax.get_xaxis_transform(),
        )
        txt(0.055, top, title, 15, weight="bold")
        txt(0.796, top, "Power bounds", 12.8, weight="bold")
        for i, (label, k) in enumerate(items):
            y = len(items) - 1 - i
            left, right = (float(a) * 100 for a in results[k])
            ax.plot([left, right], [y, y], lw=4.8, color=ACCENT, solid_capstyle="butt")
            ax.plot(
                [left, right],
                [y, y],
                lw=0,
                marker="|",
                mew=2.15,
                markersize=16,
                color=ACCENT,
            )
            ax.plot([left], [y], marker="o", ms=5 if high == 100 else 0, color=ACCENT)
            ytxt = bottom + (0.5 + y) / len(items) * ax.get_position().height
            txt(0.055, ytxt, label, 13.2)
            txt(0.796, ytxt, interval(results[k]), 13.2, ACCENT, weight="bold")

    panel(
        0.807,
        0,
        100,
        [0, 20, 40, 60, 80, 100],
        [
            ("Matter range 0.280 to 0.310", "wide"),
            ("Matter range 0.288 to 0.310", "narrow"),
        ],
        "No external matter measurement",
    )
    line(0.055, 0.95, 0.535)
    panel(
        0.49,
        77,
        81,
        [77, 78, 79, 80, 81],
        [
            ("Matter coefficient SD 0.00225", "matter"),
            ("Two densities, fixed ruler", "two_fixed"),
            ("Two densities, varying ruler", "coupled"),
            ("Exact matter coefficient 0.300", "known"),
        ],
        "With calibration  ·  enlarged scale",
    )
    line(0.055, 0.95, 0.113)
    txt(
        0.055,
        0.075,
        "The left end is guaranteed by a specified test. The right end limits every test of the two families.",
        12.7,
    )
    txt(
        0.055,
        0.037,
        "The intervals describe one forecast under assumed noise and calibration. No measured distance was fitted.",
        12.2,
        SLATE,
    )
    fig.savefig(path, dpi=152, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    figure(Path(sys.argv[1]))
