"""Rebuild the pulse illustration and check the calculator, including its continuous-time examples."""

from pathlib import Path
import json
import math
import re

from check_pulse import SPANS, run
from intervals import checked
from plateau import verify as check_plateau

ROOT = Path(__file__).resolve().parent.parent
COLOR = (SPANS[1] / SPANS[0]).middle()
W = 128


def pulse(t):
    return 0.5 * (1 + math.cos(math.pi * t / W)) if abs(t) < W else 0.0


def area(t):
    u = max(-W, min(t, W))
    return 0.5 * (W + u + W / math.pi * math.sin(math.pi * u / W))


def reading(t, duration, band=0):
    left = t - duration / 2
    right = t + duration / 2
    scale = 4 * (COLOR if band else 1)
    a = scale * (area(right) - area(left)) / duration
    b = scale * max(0, min(64, right) - max(-64, left)) / duration
    return a, b


def bins(offset=0, duration=54, band=0):
    return [
        (t, *reading(t, duration, band)) for t in range(-192 + offset, 193 + offset, 64)
    ]


def grazing(period=120, spacing=64, exposure=54, power=1):
    """Uniform brackets for a bright patch hidden throughout both adjacent exposures."""
    h = math.tau * spacing / (period * 60)
    b = h * exposure / spacing
    g = h - b / 2
    k = power
    s = math.sqrt((k + 1) / (2 * k + 3))
    scale = s ** (k + 1) * (1 - s * s) ** ((k + 2) / 2)
    moment = sum(
        math.comb(k + 1, j)
        * g ** (2 * (k + 1 - j))
        * (-1) ** j
        * (b / 2) ** (2 * j)
        / (2 * j + 1)
        for j in range(k + 2)
    )
    first = (k + 1) / 2 * scale * g * moment / ((24 if k == 1 else 96) * math.pi)
    return first * (math.sin(g) / g) ** (2 * k + 1), first / math.cos(g) ** (k + 3)


def graphic():
    # The second grid is displaced by 32 s with exactly the same integration times.
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="548" viewBox="0 0 1000 548" role="img" aria-labelledby="title desc">',
        '<title id="title">Two shapes through the same camera</title>',
        '<desc id="desc">The same smooth pulse and rectangular plateau are averaged over 54 seconds every 64 seconds. Shifting the clock by 32 seconds makes the differences larger. Artificial signals, with no random noise drawn.</desc>',
        '<rect width="1000" height="548" fill="#f8f6ee" rx="14"/>',
        '<g font-family="system-ui, sans-serif" fill="#173239">',
    ]

    def label(x, y, text, size, weight=450, anchor="start", color="#173239"):
        svg.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{weight}">{text}</text>'
        )

    label(42, 50, "One flash, two clocks", 31, 700)
    label(43, 80, "Synthetic brightness above the quiet level", 18)
    for x, name, clr in [(603, "Smooth pulse", "#b3481d"), (800, "Plateau", "#006b77")]:
        mark = (
            f'<circle cx="{x}" cy="50" r="6" fill="{clr}"/>'
            if x == 603
            else f'<rect x="{x - 6}" y="44" width="12" height="12" fill="none" stroke="{clr}" stroke-width="3"/>'
        )
        svg.append(mark)
        label(x + 15, 56, name, 18, 600, color=clr)
    for col, offset in enumerate((0, 32)):
        origin = 75 + col * 476

        def X(t):
            return origin + 196 + t * 1.12

        def Y(y):
            return 406 - y * 50

        label(
            origin, 135, ("Centered on the peak", "Shifted by 32 seconds")[col], 21, 650
        )
        for y in (0, 2, 4):
            svg.append(f'<path d="M{origin} {Y(y)}h392" stroke="#bdcaca"/>')
            label(origin - 12, Y(y) + 6, str(y) + "%", 16, anchor="end")
        for t in (-128, 0, 128):
            label(X(t), 434, ("0" if t == 0 else str(t)) + " s", 15, anchor="middle")
        series = bins(offset)
        for t, _, _ in series:
            if abs(t) > 163:
                continue
            a, b = X(max(-175, t - 27)), X(min(175, t + 27))
            svg.append(
                f'<rect x="{a:.2f}" y="166" width="{b - a:.2f}" height="240" fill="#456775" opacity=".079"/>'
            )
        path = " ".join(f"{X(t):.2f},{Y(4 * pulse(t)):.2f}" for t in range(-175, 176))
        svg.append(
            f'<path d="M{path}" fill="none" stroke="#b3481d" stroke-width="2.4"/>'
        )
        svg.append(
            f'<path d="M{X(-175)} 406H{X(-64):.2f}V206H{X(64):.2f}V406H{X(175)}" fill="none" stroke="#006b77" stroke-width="2.4" stroke-dasharray="6 5"/>'
        )
        for t, a, b in series:
            if abs(t) > 163:
                continue
            svg.append(
                f'<rect x="{X(t) - 7:.2f}" y="{Y(b) - 7:.2f}" width="14" height="14" fill="#f8f6ee" stroke="#006b77" stroke-width="2.6"/>'
            )
            svg.append(
                f'<circle cx="{X(t):.2f}" cy="{Y(a):.2f}" r="4.7" fill="#b3481d"/>'
            )
        gap = max(abs(a - b) for t, a, b in series)
        label(origin, 477, f"Largest gap    {gap:.3f} percentage points", 18, 650)
    label(
        42,
        523,
        "Lines trace continuous light. Symbols show the average in each shaded exposure.",
        18,
    )
    return "\n".join(svg + ["</g>", "</svg>", ""])


def verify(folder=ROOT):
    results = run()
    check_plateau()
    source = (folder / "pulse.html").read_text(encoding="utf-8")
    info = re.findall(
        r'<script type="application/json" id="certificates">(.*?)</script>',
        source,
        re.S,
    )
    checked(
        len(info) == 1 and json.loads(info[0]) == results, "calculator certificates"
    )
    checked(
        (folder / "pulse.svg").read_text(encoding="utf-8") == graphic(), "pulse figure"
    )
    for k in (1, 2):
        low, high = grazing(power=k)
        small, big = grazing(spacing=32, exposure=27, power=k)
        expected = 2 ** (2 * k + 3)
        checked(low / big < expected < high / small, "grazing scale")
    checked(1.64e8 < 0.01 / grazing()[1] < 0.01 / grazing()[0] < 1.65e8, "contrast")
    for offset in (0, 32):
        checked(
            math.isclose(sum(b - a for _, a, b in bins(offset)), 0.0, abs_tol=1.0e-12),
            "same duration",
        )
    print(
        "Verified six rotating-surface experiments, two threshold checks and the pulse assets."
    )
    return results


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["svg"]:
        print(graphic(), end="")
    elif sys.argv[1:] == ["data"]:
        print(json.dumps(run(), sort_keys=True, separators=(",", ":")))
    else:
        verify()
