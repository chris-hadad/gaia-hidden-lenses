"""Regenerate the overview figure and the offline control values."""

import argparse
import json
import math
from html import escape

from .common import load, require


def floor(x):
    return math.floor(10000 * x) / 100


def upper(x):
    return math.ceil(10000 * x) / 100


def table():
    data = load("evidence")
    outcomes = load("prices")
    out = {}
    for k in ("long", "short"):
        p = outcomes[k]
        record = data[k]["projection"]["price"]
        needs = data["supply"]["resources"][k]
        out[k] = dict(
            project=upper(record["ceiling_800"]),
            fit=floor(p["profile"]["at"][0]["power"]),
            reduced=floor(p["profile4"]["at"][0]["power"]),
            complete=floor(p["uncut"]["at"][0]["power"]),
            old=upper(
                next(x for x in data["early"]["values"] if x["epoch"] == k)[
                    "ceiling_800"
                ]
            ),
            n=p["profile"]["costs"][0]["n"],
            attempts=needs["supplies"][0]["full"]["proposals"],
            baseline=data["windows"]["windows"][k]["noise"]["span"],
        )
    out["one"] = [
        [float(k) * 100, floor(z["at"][0]["power"]), z["costs"][0].get("n")]
        for k, z in sorted(outcomes["single"].items(), key=lambda x: float(x[0]))
    ]
    return out


def svg():
    x = table()
    a = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="504" viewBox="0 0 1080 504" role="img" aria-labelledby="title desc">',
        '<title id="title">Using the same two sets of measurements</title>',
        '<desc id="desc">For 800 artificial wide pairs, the projected component has a power ceiling of 70.19 percent. A fit to the same measurements has a floor of 93.31 percent. Both figures are for the longer observation model.</desc>',
        '<rect width="1080" height="504" rx="17" fill="#f7f5ed"/>',
        '<g font-family="Arial, Helvetica, sans-serif" fill="#152e3b">',
    ]

    def text(left, base, s, size=20, weight=400, color="#152e3b", anchor="start"):
        a.append(
            f'<text x="{left}" y="{base}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{escape(s)}</text>'
        )

    def line(x1, y, x2, h, color, width, dash=""):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        a.append(
            f'<path d="M{x1} {y}L{x2} {h}" stroke="{color}" stroke-width="{width}"{extra}/>'
        )

    text(36, 53, "Which motion survives hidden companions?", 34, 700)
    text(37, 91, "Chance of detecting a 15% faster orbit in 800 artificial pairs", 24)
    start, length = 338, 682

    def scale(r):
        return round(start + length * r / 100, 3)

    for j in [0, 20, 40, 60, 80, 100]:
        color = "#152e3b" if j == 80 else "#566872"
        text(scale(j), 150, str(j) + "%", 19, 700 if j == 80 else 400, color, "middle")
        line(
            scale(j),
            164,
            scale(j),
            407,
            "#74858a" if j == 80 else "#d1d5ce",
            2 if j == 80 else 1,
            "5 4" if j == 80 else "",
        )
    text(36, 150, "26.25-year baseline", 20, 700)
    for top, label, y, val in [
        (True, "Projection alone", 206, x["long"]["project"]),
        (False, "Joint fit", 294, x["long"]["fit"]),
        (False, "No old slope", 382, x["long"]["reduced"]),
    ]:
        color = "#a94220" if top else "#00685f"
        text(36, y - 5, label, 23, 700)
        text(
            36,
            y + 23,
            ("At most " if top else "At least ") + f"{val:.2f}%",
            21,
            700,
            color,
        )
        edge = scale(val)
        line(start, y, start + length, y, "#e1e4dd", 11)
        line(start if top else edge, y, edge if top else start + length, y, color, 11)
        a.append(f'<circle cx="{edge}" cy="{y}" r="10" fill="{color}"/>')
    text(
        36,
        450,
        "Colour marks the allowed side of each bound. The dashed line is the 80% goal.",
        21,
    )
    text(
        36,
        481,
        "Known mass and distance, 1% false alarms, independent 80% returns. No observations.",
        19,
        400,
        "#445862",
    )
    return "\n".join(a + ["</g>", "</svg>"]) + "\n"


def encoded():
    return json.dumps(table(), separators=(",", ":"), allow_nan=False)


def check():
    from pathlib import Path

    root = Path(__file__).resolve().parents[2]
    require((root / "baseline.svg").read_bytes() == svg().encode(), "illustration")
    require(
        ("const bounds=" + encoded() + ";").encode()
        in (root / "baseline.html").read_bytes(),
        "control table",
    )
    return table()


if __name__ == "__main__":
    import sys

    p = argparse.ArgumentParser()
    c = p.add_mutually_exclusive_group(required=True)
    c.add_argument("--svg", action="store_true")
    c.add_argument("--table", action="store_true")
    opt = p.parse_args()
    sys.stdout.buffer.write((svg() if opt.svg else encoded() + "\n").encode("utf-8"))
