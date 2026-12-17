"""Regenerate the same-sample power chart from conservative printed bounds."""

from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAPER = "#faf9f5"
INK = "#142c38"
MUTED = "#445864"
GREEN = "#055f54"
CLAY = "#993b24"
RULE = "#d8ddda"
GOLD = "#975b0c"


def draw(filename):
    fig = plt.figure(figsize=(10, 7), facecolor=PAPER)
    chart = fig.add_axes([0, 0, 1, 1])
    chart.set(xlim=(0, 100), ylim=(0, 100))
    chart.axis("off")

    def label(x, y, text, size=12, color=INK, bold=False, align="left"):
        chart.text(
            x,
            y,
            text,
            ha=align,
            va="center",
            color=color,
            fontsize=size,
            weight="bold" if bold else "normal",
            fontfamily="DejaVu Sans",
        )

    def x(level):
        return 33 + 46 * (level - 65) / 30

    label(4, 94, "Which distance comparisons reveal the turn?", 20, bold=True)
    label(4, 88, "One forecast  /  5% false-alarm limit  /  80% power goal", 13, MUTED)
    label(
        4, 78, "A    Allow an arbitrary brightness step at redshift 0.10", 14, bold=True
    )
    label(4, 47, "B    No added step, changing only which rows we keep", 14, bold=True)
    label(96, 72, "Power", 10, MUTED, True, "right")
    for v in range(65, 96, 5):
        for a, b in [(54, 69), (22, 40)]:
            chart.plot(
                [x(v), x(v)],
                [a, b],
                color=GOLD if v == 80 else RULE,
                linewidth=1.6 if v == 80 else 0.8,
                linestyle="--" if v == 80 else "-",
                zorder=1,
            )
        label(
            x(v), 72, str(v) + "%", 9.6, GOLD if v == 80 else MUTED, v == 80, "center"
        )

    def row(y, text, lo, hi, shown, color):
        label(4, y, text, 12, bold=True)
        label(96, y, shown, 11.5, color, True, "right")
        edge = lo if lo else 69
        chart.plot([x(edge), x(hi)], [y, y], color=color, lw=3, zorder=2)
        if lo is None:
            chart.plot(x(edge), y, "<", ms=9, color=color, zorder=3)
        else:
            chart.plot(x(edge), y, "o", ms=9, color=color, zorder=3)
        chart.plot(x(hi), y, "|", mew=2, ms=15, color=color, zorder=3)

    row(65, "All 2,884 rows", 81.1, 82.5, "81.1–82.5%", GREEN)
    row(57, "Spline summary", None, 78.6, "≤ 78.6%", CLAY)
    row(36, "Above 0.0233", 88.3, 93.1, "88.3–93.1%", GREEN)
    row(27, "Above 0.10", 68.4, 77.7, "68.4–77.7%", CLAY)
    chart.plot([4, 96], [18, 18], lw=1, color=RULE)
    label(
        4,
        13,
        "Dot = attainable power      Bar = ceiling      Arrow = only the ceiling shown",
        11,
        INK,
    )
    label(
        4,
        7,
        "Fixed 147 Mpc ruler and a separate matter reading (SD 0.00225). No observed distances fitted.",
        10,
        MUTED,
    )
    if Path(filename).exists():
        raise ValueError("choose a new output path")
    fig.savefig(filename, dpi=180, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw(sys.argv[1])
