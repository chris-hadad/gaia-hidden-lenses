"""Draw the analytic light limit and optimal fixed-design signal."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from passage import best, MILLION

INK = "#102F40"
MUTED = "#47636E"
LINE = "#D7E4E3"
SEA = "#006D65"
RUST = "#B04722"


def draw(path):
    fig = plt.figure(figsize=(13.4, 7.5), facecolor="white")

    def note(x, y, msg, size=13, **kw):
        fig.text(x, y, msg, va="center", fontsize=size, color=kw.pop("color", INK), **kw)

    note(0.046, 0.930, "How little foreground light can hide the curve?", 23.2, weight="bold")
    note(
        0.046,
        0.870,
        "Model example    /    Half a solar mass    /    Relative parallax 100 mas    /    One fixed direction",
        12.9,
        color=MUTED,
    )
    note(0.046, 0.777, "1    Two explanations for one track", 15.4, weight="bold")
    note(0.524, 0.777, "2    What an ideal schedule can recover", 15.4, weight="bold")

    left = fig.add_axes([0.089, 0.238, 0.368, 0.445])
    right = fig.add_axes([0.569, 0.238, 0.367, 0.445])
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=LINE)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=11.6, colors=MUTED)

    model = best(0.001, True)
    points = sorted([500.0 + i for i in range(0, 1001, 4)] + [model.middle])
    curves = [model.curves(x) for x in points]
    bare = [s - x for x, (s, t, g, v) in zip(points, curves)]
    line = [t - x for x, (s, t, g, v) in zip(points, curves)]
    common = [g * s - x for x, (s, t, g, v) in zip(points, curves)]
    left.set_xlim(480, 1520)
    left.set_ylim(0.20, 0.88)
    left.set_xticks([500, 750, 1000, 1250, 1500])
    left.set_yticks([0.2, 0.4, 0.6, 0.8])
    note(0.089, 0.715, "Offset from the original motion (mas)", 11.5, color=MUTED)
    left.set_xlabel("Unlensed separation (mas)", labelpad=8, color=MUTED, fontsize=11.8)
    left.fill_between(points, common, line, color="#F6E9E4")
    left.plot(points, line, c=RUST, lw=2.4, linestyle=(0, (5, 2.5)))
    left.plot(points, common, c=INK, lw=6.6, alpha=0.92, solid_capstyle="round")
    left.plot(points, bare, c=SEA, lw=2.65, zorder=4, linestyle=(0, (2.4, 1.8)))
    s, t, g, v = model.curves(model.middle)
    left.scatter(
        [model.middle],
        [g * s - model.middle],
        s=84,
        facecolor=INK,
        edgecolor="white",
        lw=1.4,
        zorder=6,
    )
    left.annotate(
        "Straight rival",
        xy=(1010, 0.537),
        xytext=(1080, 0.72),
        color=RUST,
        fontsize=11.5,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=RUST, shrinkB=3),
    )
    left.annotate(
        "Same recorded\nposition",
        xy=(model.middle, g * s - model.middle),
        xytext=(505, 0.312),
        color=INK,
        fontsize=11.3,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=INK, shrinkB=6),
    )
    left.annotate(
        "Lens",
        xy=(595, 0.685),
        xytext=(720, 0.796),
        fontsize=11.8,
        color=SEA,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=SEA),
    )

    caps = range(221)
    note(0.569, 0.715, "Largest guaranteed gap at unit precision (mas)", 11.5, color=MUTED)
    right.set_ylim(-0.003, 0.081)
    right.set_xlim(0, 220)
    right.set_yticks([0, 0.02, 0.04, 0.06, 0.08])
    right.set_xticks([0, 50, 100, 150, 200])
    right.set_xlabel(
        "Foreground share allowed (parts per million)", labelpad=8, color=MUTED, fontsize=11.8
    )
    for ordered, color, style in [(False, RUST, (0, (5, 2))), (True, SEA, "solid")]:
        v = [best(x / MILLION, ordered).delta for x in caps]
        end = best(0.001, ordered).threshold * MILLION
        right.plot(caps, v, ls=style, color=color, lw=2.7)
        right.scatter([end], [0], s=82, color=color, edgecolor="white", lw=1.25, zorder=5)
        right.text(
            end + 2.0, 0.006, f"{end:.0f} ppm", ha="left", fontsize=11.4, color=color, weight="bold"
        )
    right.annotate(
        "Decreasing leakage",
        xy=(74, best(0.000074).delta),
        xytext=(72, 0.062),
        color=SEA,
        fontsize=11.4,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=SEA),
    )
    right.annotate(
        "Free leakage",
        xy=(46, best(0.000046, False).delta),
        xytext=(6, 0.016),
        fontsize=11.4,
        color=RUST,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=RUST),
    )
    fig.add_artist(
        plt.Line2D([0.046, 0.954], [0.112, 0.112], transform=fig.transFigure, color=LINE)
    )
    note(
        0.046,
        0.056,
        "At about 180 parts per million, even leakage that decreases as the stars separate can erase the distinction.",
        12.45,
    )
    fig.savefig(path, dpi=160, metadata={"Software": "Python and Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
