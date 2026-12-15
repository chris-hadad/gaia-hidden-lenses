"""Plot all available detector indices, grouped by visit period and detector."""

from pathlib import Path
from statistics import median
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from replay import read_table
from windows import read_windows, INDICES

INK = "#152D3C"
SUB = "#3D5763"
EARLY = "#AB3D23"
LATE = "#006F64"
BAND = "#E2F1EE"


def figure(path):
    visits = read_table()
    rows = read_windows(visits)
    fig = plt.figure(figsize=(12, 7.55), facecolor="white")
    fig.text(
        0.048,
        0.925,
        "Where would the reported position fall?",
        fontsize=23,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.048,
        0.87,
        "Gaia DR4  ·  Fitted along-scan position in the nominal coordinates of a 12-sample strip",
        fontsize=14,
        color=SUB,
    )
    handles = [
        Line2D([], [], color=c, marker=marker, lw=2, markersize=7)
        for c, marker in ((EARLY, "o"), (LATE, "s"))
    ]
    handles.append(Patch(facecolor=BAND, edgecolor="#97C4BC"))
    fig.legend(
        handles,
        ["Early visits", "Late visits", "Nominal strip  (−0.5 to 11.5)"],
        frameon=False,
        loc="center left",
        bbox_to_anchor=(0.037, 0.80),
        ncol=3,
        fontsize=12.5,
        labelcolor=INK,
        columnspacing=2.0,
    )
    for i, key in enumerate(("0834", "0996")):
        ax = fig.add_axes([0.092 + i * 0.476, 0.215, 0.386, 0.435])
        ax.axhspan(-0.5, 11.5, color=BAND, zorder=0)
        for edge in (-0.5, 11.5):
            ax.axhline(edge, lw=1.0, color="#81AFA5")
        ax.set(
            xlim=(1.48, 9.52),
            ylim=(-14.0, 24.0),
            xticks=range(2, 10),
            yticks=(-10, -5, 0, 5, 10, 15, 20),
        )
        ax.tick_params(length=0, labelcolor=SUB, labelsize=12, pad=7)
        ax.grid(axis="y", color="#ADBEC1", alpha=0.37, lw=0.8)
        ax.spines[:].set_visible(False)
        ax.set_xlabel(
            "Detector number in the astrometric field",
            fontsize=11.5,
            color=SUB,
            labelpad=9,
        )
        if not i:
            ax.set_ylabel("Sample index", fontsize=12, color=SUB, labelpad=10)
        cells = [(v, r) for v, r in zip(visits, rows, strict=True) if v["event"] == key]
        for phase, c, marker, dx in (
            ("early", EARLY, "o", -0.082),
            ("late", LATE, "s", 0.082),
        ):
            data = [
                [r[col] for v, r in cells if v["phase"] == phase and r[col] is not None]
                for col in INDICES
            ]
            x = [j + dx for j in range(2, 10)]
            bottom, top = ax.get_ylim()
            if any(min(v) <= bottom or max(v) >= top for v in data):
                raise ValueError("Plot bounds would clip a detector range")
            ax.vlines(
                x,
                list(map(min, data)),
                list(map(max, data)),
                color=c,
                lw=2.0,
                alpha=0.8,
            )
            ax.plot(
                x,
                list(map(median, data)),
                marker=marker,
                ms=7.5,
                mec="white",
                mew=1.0,
                color=c,
                lw=1.8,
                linestyle="-" if phase == "early" else "--",
                zorder=4,
            )
        a, b = (61, 94) if not i else (191, 299)
        ax.set_title(
            f"#{key}", loc="left", color=INK, fontsize=18, weight="bold", pad=12
        )
        ax.set_title(
            f"{a} of {b} early positions outside",
            loc="right",
            color=EARLY,
            fontsize=12,
            pad=13,
        )
    fig.text(
        0.048,
        0.081,
        "Medians and ranges of available values. Four late visits lack comparisons. One visit falls between periods.",
        fontsize=11.7,
        color=SUB,
    )
    fig.text(
        0.048,
        0.038,
        "Derived from ESA/Gaia/DPAC  ·  Two selected sources  ·  First sample centre = 0, last = 11",
        fontsize=11,
        color=SUB,
    )
    fig.savefig(path, dpi=160, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    figure(Path(sys.argv[1]))
