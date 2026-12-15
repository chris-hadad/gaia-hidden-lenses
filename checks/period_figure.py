"""Draw the period comparison. One stack per disjoint interval, keeping losses."""

from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

from strips import load_tables, controls_table, parsed, read_counts, total

INK = "#142F3D"
MUTED = "#435C67"
COLORS = ["#AE4327", "#006E61", "#667891", "#DFE7EA"]
HEAD = ["Large", "Stable", "Other", "Missing"]
PERIODS = [
    ("Earlier pole scans", "Before 1,166", ("early",)),
    ("Original interval", "1,166 – 1,190", ("original", "overlap")),
    ("Rest of transition", "1,190 – 1,192.1", ("transition",)),
    ("Ordinary scan law", "1,192.1 – 1,316.49", ("ordinary",)),
    ("Decontamination", "1,316.49 – 1,389.113", ("cleaning",)),
    ("Later mission", "From 1,389.113", ("late",)),
]


def report(raw):
    stars = controls_table(parsed(raw["controls.csv"]))
    data = read_counts(raw["strips.csv"], stars)
    total_seen = 0
    rows = []
    for name, dates, period in PERIODS:
        s = total(data, stars, period)
        n = s["offered"]
        counts = [s["large"], s["stable"], s["compared"] - s["large"] - s["stable"], n - s["compared"]]
        if min(counts) < 0 or sum(counts) != n:
            raise ValueError("Disjoint counts required")
        rows.append((name, dates, n, counts))
        total_seen += n
    if total_seen != sum(r["offered"] for r in data.values()):
        raise ValueError("Period loss or double count")
    return rows, len(stars)


def figure(path):
    rows, nstar = report(load_tables())
    fig = plt.figure(figsize=(13.5, 8.3), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")

    def text(x, y, s, size=12, c=INK, weight="normal", ha="left"):
        return ax.text(x, y, s, fontsize=size, color=c, fontweight=weight, ha=ha, va="center")

    text(0.045, 0.935, "When did the two coordinates disagree?", 23, INK, "bold")
    text(
        0.045,
        0.877,
        f"Gaia DR4   ·   {nstar} comparison stars   ·   All delivered visit IDs in each interval",
        14,
        MUTED,
    )
    text(0.045, 0.795, "Period", 12, MUTED, "bold")
    text(0.273, 0.795, "Share of delivered visits", 12, MUTED, "bold")
    xvals = [0.715, 0.79, 0.861, 0.95]
    for x, c, k in zip(xvals, COLORS, HEAD):
        text(x, 0.795, k, 12, c if k != "Missing" else MUTED, "bold", "right")
    a, b = 0.273, 0.625
    for i, (label, dates, n, parts) in enumerate(rows):
        y = 0.728 - 0.086 * i
        ax.plot([0.045, 0.955], [y + 0.044] * 2, color="#D5E1DE", lw=0.85)
        text(0.045, y + 0.012, label, 12.6, INK, "bold")
        text(0.045, y - 0.018, dates, 11.2, MUTED)
        at = a
        for j, (x, count, c) in enumerate(zip(xvals, parts, COLORS)):
            width = (b - a) * count / n if n else 0
            if width:
                ax.add_patch(Rectangle((at, y - 0.018), width, 0.036, facecolor=c, linewidth=0))
                at += width
            text(
                x,
                y,
                f"{count:,}",
                13,
                c if count and j < 3 else INK,
                "bold" if count else "normal",
                "right",
            )
        if n and abs(at - b) > 1.0e-9:
            raise ValueError("Unaccounted visit")
        if not n:
            text(a, y, "No delivered visits", 11, MUTED)
    ax.plot([0.045, 0.955], [0.25] * 2, color="#D5E1DE", lw=0.85)
    labels = [
        ("Large, opposite ends", 0.045),
        ("Stable, both inside", 0.32),
        ("Neither rule", 0.584),
        ("No usable pair", 0.78),
    ]
    for c, (label, x) in zip(COLORS, labels):
        ax.add_patch(Rectangle((x, 0.19), 0.013, 0.022, facecolor=c))
        text(x + 0.021, 0.201, label, 12.3, INK)
    text(
        0.045,
        0.133,
        "Dates are spacecraft revolutions (OBMT). The scan mode changed over 1,189.3–1,192.1.",
        12,
        MUTED,
    )
    text(
        0.045,
        0.091,
        "The original interval includes the beginning of that transition. A missing pair is an unknown result.",
        12,
        MUTED,
    )
    text(
        0.045,
        0.049,
        "These stars share scanning times and calibrations. The bars describe this sample only.",
        12,
        MUTED,
    )
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for item in ax.texts:
        bb = item.get_window_extent(renderer)
        if not (bb.x0 > 0 and bb.x1 < fig.bbox.width and bb.y0 > 0 and bb.y1 < fig.bbox.height):
            raise ValueError("Clipped label")
    fig.savefig(path, dpi=160, metadata={"Software": "Gaia image coordinate comparison"})
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -B checks/period_figure.py OUTPUT.png")
    figure(Path(sys.argv[1]))
