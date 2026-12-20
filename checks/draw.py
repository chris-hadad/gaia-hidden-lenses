"""Build a self-contained SVG and the exact data block used by the offline calculator."""

import json
import math
from pathlib import Path
from statistics import NormalDist
import sys

HOME = Path(__file__).resolve().parent
M = 706923821664


def rates(rows):
    out = {}
    for name, v in rows.items():
        rec = [v["lower"], v["upper"]]
        for n in (1, M):
            cutoff = -NormalDist().inv_cdf(0.05 / n)
            rec.extend([0.5 * math.erfc((cutoff - x) / math.sqrt(2)) for x in rec[:2]])
        out[name] = rec
    return out


def block(rows):
    return json.dumps(rates(rows), sort_keys=True, separators=(",", ":"))


def graphic(rows):
    table = rates(rows)
    teal = "#006454"
    orange = "#a74018"
    ink = "#172d38"
    slate = "#385260"
    center = [290, 534, 778]
    base = 414
    height = 245
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="560" viewBox="0 0 960 560" role="img" aria-labelledby="title desc">',
        '<title id="title">Detecting a third source between two bright neighbors</title>',
        '<desc id="desc">One repeat versus all four passes, in a synthetic example. At half an arcsecond the chances are about 8 and 11 percent, at one arcsecond 23 and 57 percent, and at two arcseconds 98 and nearly 100 percent.</desc>',
        '<rect width="960" height="560" rx="15" fill="#f6f6f1"/>',
        '<g font-family="Arial, Helvetica, sans-serif">',
    ]

    def label(x, y, s, size=20, color=ink, anchor="start", weight=400):
        svg.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-weight="{weight}" font-size="{size}" text-anchor="{anchor}">{s}</text>'
        )

    label(40, 51, "How often can we detect the middle source?", 34, weight=700)
    label(
        41,
        87,
        "Synthetic Y-like spectrum  ·  5% false alarm at one location  ·  Known optics",
        22,
        slate,
    )
    for x, c, s in [(42, orange, "One repeat"), (265, teal, "All four passes")]:
        svg.append(f'<rect x="{x}" y="110" width="23" height="20" rx="3" fill="{c}"/>')
        label(x + 34, 128, s, 21, weight=700)
    label(918, 128, "Best guaranteed power", 20, slate, "end")
    for n in (0, 40, 80, 100):
        y = base - height * n / 100
        joined = ' stroke-dasharray="5 6"' if n == 80 else ""
        color = ink if n == 80 else "#bac9c7"
        svg.append(
            f'<path d="M121 {y}H918" fill="none" stroke="{color}" stroke-width="1.5"{joined}/>'
        )
        label(
            103,
            y + 7,
            f"{n}%",
            20,
            ink if n == 80 else slate,
            "end",
            700 if n == 80 else 400,
        )
    for x, s in zip(center, ("0.5", "1", "2"), strict=True):
        for dx, n, c in [(-57, 1, orange), (57, 4, teal)]:
            lo, hi = table[f"Y{n}-{s}"][2:4]
            pct = 100 * (lo + hi) / 2
            top = base - height * pct / 100
            v = ">99.9%" if pct > 99.95 else f"{pct:.1f}%"
            svg.append(
                f'<rect x="{x + dx - 52}" y="{top:.3f}" width="104" height="{base - top:.3f}" rx="4" fill="{c}"/>'
            )
            label(
                x + dx,
                round(top + 32 if pct > 25 else top - 12, 2),
                v,
                22,
                "white" if pct > 25 else c,
                "middle",
                700,
            )
        label(x, 449, f"{s}″", 25, ink, "middle", 700)
    label(520, 485, "Distance from the middle to each neighbor", 21, ink, "middle")
    label(
        41,
        534,
        "Each neighbor is 50 times the 240 µJy peak. Gain can vary by ±0.5%.",
        21,
        slate,
    )
    return "\n".join(svg + ["</g>", "</svg>", ""])


def expected():
    return json.loads((HOME / "bounds.json").read_text(encoding="utf-8"))["rows"]


if __name__ == "__main__":
    if sys.argv[1:] == ["data"]:
        print(block(expected()))
    elif not sys.argv[1:]:
        sys.stdout.buffer.write(graphic(expected()).encode("utf-8"))
    else:
        raise SystemExit(
            "Use draw.py for SVG or draw.py data for the calculator block."
        )
