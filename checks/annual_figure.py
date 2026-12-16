"""Unresolved light, recorded angular position and a way to tell the models apart."""

from pathlib import Path
import sys
from math import cos

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from annual import TAU, E, Z, LIGHT, observe, orbit, anomaly

INK, SEA, RUST, MUTED, GRID = "#102F40", "#006D65", "#B04722", "#456370", "#D9E6E6"


def curves(count=361):
    o = orbit()
    for j in range(count):
        t = 2 * j / (count - 1) - 1
        a, b = observe(t, o)
        phi = anomaly(TAU * t, E - TAU * LIGHT * Z)
        velocity = 4.74047 * TAU * o.depth * cos(phi) / (1 - o.e * cos(phi))
        yield t, a[0], b[0], a[1], b[1], 0.0, velocity


def draw(path):
    t, f1, f2, e1, e2, v1, v2 = list(zip(*curves()))
    fig = plt.figure(figsize=(13.6, 7.8), facecolor="white")

    def text(x, y, words, size=12.5, color=INK, **kw):
        fig.text(x, y, words, va="center", fontsize=size, color=color, **kw)

    text(0.045, 0.94, "Two masses, one light curve and one image path", 23, weight="bold")
    text(
        0.045,
        0.878,
        "An ideal observer follows an annual ellipse. In the heavier model, the background star orbits an unseen companion.",
        12.4,
        MUTED,
    )
    handles = [Line2D([0], [0], color=SEA, lw=3.8), Line2D([0], [0], color=RUST, lw=2.5, ls=(0, (4, 2.8)))]
    fig.legend(
        handles,
        ["5 solar masses  ·  single source", "10 solar masses  ·  orbiting source"],
        frameon=False,
        ncol=2,
        loc="center left",
        bbox_to_anchor=(0.036, 0.805),
        fontsize=13,
        labelcolor=INK,
    )
    for left, width, name, series, ticks, limits in [
        (0.083, 0.371, "Brightness relative to baseline", (f1, f2), [1.0, 1.4, 1.8, 2.2], (0.91, 2.28)),
        (0.568, 0.389, "East position of the light centre (mas)", (e1, e2), [-1.5, 0, 1.5], (-2.0, 2.0)),
        (
            0.083,
            0.874,
            "Radial velocity of the source (km/s, positive away)",
            (v1, v2),
            [-12, 0, 12],
            (-15, 15),
        ),
    ]:
        last = width > 0.5
        bottom = 0.186 if last else 0.513
        text(left, bottom + 0.222, name, 13.5, weight="bold")
        ax = fig.add_axes([left, bottom, width, 0.176])
        ax.set(xlim=(-1, 1), xticks=[-1, -0.5, 0, 0.5, 1], ylim=limits, yticks=ticks)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=0.9)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.tick_params(length=0, pad=6, labelsize=11, colors=MUTED)
        ax.plot(t, series[0], lw=4, color=SEA, solid_capstyle="round")
        ax.plot(t, series[1], lw=2.5, color=RUST, ls=(0, (4, 2.8)))
        if last:
            ax.set_xlabel("Observer time in years", fontsize=12, color=MUTED, labelpad=6)
    text(
        0.045,
        0.043,
        "The models agree in brightness and both sky coordinates at every time. Radial velocities could distinguish them.",
        12.3,
        INK,
    )
    fig.savefig(path, dpi=144, metadata={"Software": "Annual orbit calculation"})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
