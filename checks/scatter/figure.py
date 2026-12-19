"""Rebuild the screening figure using the checked analytical grid in the offline page."""

from pathlib import Path
import sys
import re
import json
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt


def source():
    text = (Path(__file__).resolve().parents[2] / "scatter.html").read_text()
    match = re.search(
        r'<script type="application/json" id="results">(.+?)</script>', text, re.S
    )
    d = json.loads(match[1])
    if len(d["grid"]) != 41 or d["rank"] != 2815:
        raise ValueError("grid")
    return d["grid"]


def draw(dest):
    if dest.exists():
        raise ValueError("choose a new file")
    cases = source()
    bg = "#fbfaf5"
    ink = "#132f3e"
    soft = "#3f5b67"
    green = "#006851"
    rust = "#a0401a"
    grid = "#c6d2cd"
    fig = plt.figure(figsize=(11.5, 6.5), facecolor=bg)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 1150), ylim=(650, 0))
    ax.axis("off")

    def text(x, y, s, sz=12, color=ink, bold=False, align="left"):
        ax.text(
            x,
            y,
            s,
            fontsize=sz,
            color=color,
            fontweight="bold" if bold else "normal",
            ha=align,
            va="center",
            fontfamily="DejaVu Sans",
        )

    def rule(x, y, x2, y2, color=grid, lw=1, ls="-"):
        ax.plot([x, x2], [y, y2], color=color, lw=lw, ls=ls, solid_capstyle="butt")

    def x(j):
        return 105 + 14.7 * j

    def y(prob):
        return 504 - 282 * prob

    text(47, 38, "COSMIC DISTANCES     /     SCREENING", 10, green, True)
    text(
        1102,
        38,
        "Hypothetical noise   ·   2,815 retained draws",
        11,
        soft,
        False,
        "right",
    )
    text(45, 91, "What can 2% screening hide?", 25, ink, True)
    text(
        47,
        136,
        "Best guaranteed chance of detecting 7% less scatter while limiting false alarms to 5%.",
        14,
        soft,
    )
    text(46, 182, "Detection probability", 12, ink, True)
    for t in [0, 20, 40, 60, 80, 100]:
        v = y(t / 100)
        rule(x(0), v, x(40), v, ink if t == 80 else grid, 1.1, "--" if t == 80 else "-")
        text(87, v, str(t) + "%", 11, soft, False, "right")
    for j in [0, 10, 20, 30, 40]:
        text(x(j), 530, str(j // 10) + "%", 12, ink, j == 20, "center")
    text(x(20), 566, "Maximum rejection probability per draw", 12, ink, True, "center")
    rule(x(20), y(1), x(20), y(0), ink, 1.1)
    for idx, color, stroke, shape in [
        (1, green, "-", "o"),
        (0, rust, (0, (4, 2)), "s"),
    ]:
        row = [sum(t["cases"][idx]) * 0.5 for t in cases]
        ax.plot(
            [x(t["lost"]) for t in cases],
            [y(p) for p in row],
            lw=3.1,
            color=color,
            ls=stroke,
        )
        ax.scatter(
            x(20),
            y(row[20]),
            s=93,
            color=color,
            edgecolor=bg,
            lw=1.5,
            marker=shape,
            zorder=5,
        )
    rule(754, 200, 754, 539)
    text(795, 211, "AT THE 2% MARK", 10, soft, True)
    for idx, top, color, label, detail, marker in [
        (1, 262, green, "Outliers first", "Can reach the 80% goal", "o"),
        (0, 415, rust, "Any pattern", "No 80% guarantee", "s"),
    ]:
        ax.scatter(805, top, s=76, marker=marker, color=color)
        text(829, top, label, 14, color, True)
        text(794, top + 53, f"{50 * sum(cases[20]['cases'][idx]):.1f}%", 26, ink, True)
        text(795, top + 97, detail, 12, soft)
    rule(48, 599, 1101, 599)
    text(
        47,
        624,
        "Centered normal draws before screening. Each test protects against every screen allowed at that point.",
        11,
        soft,
    )
    fig.savefig(dest, dpi=144, facecolor=bg, metadata={"Software": "Cosmic distances"})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
