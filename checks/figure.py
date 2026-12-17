"""Regenerate the overview from the independent synthetic histories. Matplotlib only."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from independent import T, X, EPS, NODES, compare, match, profile, q, check

INK = "#143444"
MUTED = "#42606C"
TEAL = "#006E67"
RUST = "#B54821"
BLUE = "#175C9B"
PLUM = "#864698"
GRID = "#D9E4E5"
PALE = "#F1F7F5"


def draw(path):
    summary = check()
    if path.exists():
        raise FileExistsError("Choose a new output file.")
    f = plt.figure(figsize=(12.0, 9.2), facecolor="white")

    def label(x, y, s, size=12, color=INK, **kwargs):
        f.text(x, y, s, fontsize=size, color=color, va="center", **kwargs)

    def plotbox(y, h):
        ax = f.add_axes([0.095, y, 0.84, h])
        ax.tick_params(axis="both", length=0, labelsize=11.8, labelcolor=MUTED, pad=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=0.9)
        return ax

    def key(y, items):
        handles = [Line2D([], [], color=c, lw=3, ls=style) for _, c, style in items]
        f.legend(
            handles,
            [s for s, _, _ in items],
            ncol=2,
            loc="center left",
            bbox_to_anchor=(0.083, y),
            frameon=False,
            labelcolor=INK,
            fontsize=12.6,
            columnspacing=2.0,
            handlelength=2.6,
        )

    label(0.055, 0.953, "A turn hidden by thirteen distance ratios", 23, weight="bold")
    label(
        0.055,
        0.905,
        "Synthetic predictions at DESI DR2 redshifts   •   No measured distance fitted",
        13,
        MUTED,
    )
    label(
        0.055,
        0.841,
        "1    Dark-energy density in reference critical units",
        14,
        weight="bold",
    )
    key(
        0.788,
        [
            ("Turning history, m = 0.300", TEAL, "-"),
            ("Decreasing rival, m = 0.309", RUST, (0, (4, 2))),
        ],
    )
    r = profile(*match())
    xs = sorted(set([i / 500 for i in range(1166)] + [T, T + EPS, X - EPS, X, 1 / 3]))
    ax = plotbox(0.542, 0.212)
    ax.set(
        xlim=(0, 2.36),
        ylim=(-0.015, 0.895),
        yticks=[0, 0.2, 0.4, 0.6, 0.8],
        xticks=[0, T, *NODES],
        xticklabels=["0", ".295", ".510", ".706", ".934", "1.321", "1.484", "2.330"],
    )
    ax.axvspan(0, X, facecolor=PALE, zorder=-2)
    ax.plot(xs, list(map(q, xs)), lw=2.9, color=TEAL)
    ax.plot(xs, list(map(r, xs)), lw=2.6, ls=(0, (4, 2)), color=RUST)
    ax.plot(1 / 3, q(1 / 3), "o", ms=6, color=TEAL)
    ax.annotate(
        "Density peaks at z = ⅓",
        xy=(1 / 3, q(1 / 3)),
        xytext=(0.69, 0.846),
        va="center",
        color=TEAL,
        size=12,
        arrowprops=dict(arrowstyle="-", color=TEAL, lw=0.85),
    )
    ax.text(
        1.03,
        0.054,
        "All six distance pairs agree from z = .510 through 2.330",
        ha="center",
        color=INK,
        size=11.9,
    )
    label(0.515, 0.47, "Redshift z", 12, MUTED, ha="center")
    label(
        0.055, 0.401, "2    Why the low-redshift volume ratio agrees", 14, weight="bold"
    )
    key(0.35, [("Radial change", BLUE, "-"), ("Transverse change", PLUM, (0, (4, 2)))])
    ax = plotbox(0.133, 0.174)
    ax.set(
        xlim=(0, 0.6),
        ylim=(-3.25, 1.30),
        xticks=[0, 0.1, 0.2, T, 0.4, X, 0.6],
        xticklabels=["0", ".1", ".2", ".295", ".4", ".510", ".6"],
        yticks=[-3, -2, -1, 0, 1],
        yticklabels=["−3%", "−2%", "−1%", "0", "+1%"],
    )
    ax.axvspan(0, X, facecolor=PALE, zorder=-2)
    ax.axhline(0, color=MUTED, lw=1)
    ax.vlines(T, -2.04, 1.30, color=MUTED, ls=":", lw=1.2)
    x = [v for v in xs if 0 < v <= 0.6]
    samples = [compare(v) for v in x]
    for name, color, style, offset in [
        ("radial", BLUE, "-", (-0.15, 0.38)),
        ("transverse", PLUM, (0, (4, 2)), (0.06, -1.25)),
    ]:
        values = [100 * (s[name][1] / s[name][0] - 1) for s in samples]
        ax.plot(x, values, color=color, lw=2.6, ls=style)
        chosen = values[x.index(T)]
        ax.plot(T, chosen, "o", ms=6.5, color=color)
        ax.annotate(
            f"{chosen:+.3f}%".replace("-", "−"),
            xy=(T, chosen),
            xytext=(T + offset[0], chosen + offset[1]),
            size=11.9,
            color=color,
            va="center",
            arrowprops=dict(arrowstyle="-", color=color, lw=1),
        )
    ax.plot(T, 0, marker="D", ms=5, mfc="white", mec=INK, mew=1.4)
    ax.annotate(
        "Volume change 0%",
        xy=(T, 0),
        xytext=(0.296, -2.52),
        ha="center",
        va="center",
        color=INK,
        size=12,
        weight="bold",
    )
    ax.plot(X, 0, "o", ms=6, color=INK)
    label(
        0.515,
        0.063,
        "Redshift z   •   Change relative to the turning history",
        12,
        MUTED,
        ha="center",
    )
    if abs(summary["pairs"][0]["volume"][1] - summary["pairs"][0]["volume"][0]) > 1e-10:
        raise ValueError("volume marker")
    f.savefig(path, dpi=145, metadata={"Software": None}, facecolor="white")
    plt.close(f)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
