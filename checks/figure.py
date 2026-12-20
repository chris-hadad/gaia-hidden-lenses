"""Rebuild the illustration and the explorer's calibration table with Python alone."""

from math import cos, sin, pi, exp, erf, sqrt
from pathlib import Path
import json
import sys

from bounds import require

ROOT = Path(__file__).resolve().parents[1]


def diagram():
    """Same apparent length in two directions. Axes have identical scales."""
    v = 0.80
    z = 0.55
    scale = 143
    tau = 1.075
    out = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 564" role="img" aria-labelledby="title desc">
<title id="title">One speed, two answers</title>
<desc id="desc">Two velocity vectors have the same length. Across the pair the tip is inside an ellipse. At forty-five degrees it falls outside. The test counts only the second.</desc>
<rect width="1080" height="564" rx="18" fill="#f5f4ec"/>
<style>text{font-family:Arial,sans-serif;fill:#132d34} .label{font-size:19px;font-weight:bold;letter-spacing:1px}.small{font-size:19px;fill:#486068}.result{font-size:24px;font-weight:bold}.heading{font-size:32px;font-weight:bold}</style>
<text x="44" y="53" class="heading">One speed, two directions</text>
<text x="1036" y="52" text-anchor="end" class="small">Both arrows represent 0.266 km/s</text>
<path d="M44 77H1036M540 102V528" stroke="#c4cec6" stroke-width="2"/>"""
    ]
    for index, (cx, ang, color) in enumerate(
        [(276, 90, "#006e62"), (804, 45, "#af431c")]
    ):
        cy = 307
        length = scale * v
        a = ang * pi / 180
        deproj = v * sqrt((cos(a) / z) ** 2 + sin(a) ** 2)
        inside = deproj <= tau
        label = "ACROSS THE PAIR" if inside else "AT 45 DEGREES"
        result = "Inside" if inside else "Outside"
        out.append(f'''<g transform="translate({cx} {cy})">
<text y="-188" class="label" text-anchor="middle">{label}</text>
<ellipse rx="{scale * tau * z:.3f}" ry="{scale * tau:.3f}" fill="#dfe8e1" stroke="#335d67" stroke-width="3"/>
<circle r="{length:.3f}" fill="none" stroke="#778d8e" stroke-dasharray="6 6" stroke-width="2"/>
<path d="M-178 0H178M0 -164V164" stroke="#819399" stroke-width="1.5"/>
<text x="129" y="24" class="small">Along</text>
<g transform="rotate({-ang})" fill="{color}">
<path d="M0 0H{length - 10:.3f}" stroke="{color}" stroke-width="7" stroke-linecap="round"/>
<path d="M{length:.3f} 0l-19 -10v20z"/>
</g>
<circle r="6" fill="#132d34"/>
<text y="206" text-anchor="middle" class="result" style="fill:{color}">{result} · {deproj:.3f} {"&lt;" if inside else "&gt;"} 1.075</text>
</g>''')
    return "\n".join(out) + "\n</svg>\n"


def clean(multiplier, order=64, steps=16):
    """Direct Gaussian probability for the count display. The certificate is separate."""
    s = 0.12
    v = 1.075
    phase = [
        (cos((2 * j + 1) * pi / order), sin((2 * j + 1) * pi / order))
        for j in range(order // 2)
    ]
    score = 0.0
    for i in range(steps + 1):
        z = 0.35 + 0.4 * i / steps
        terms = 0.0
        for ca, sa in phase[: order // 4]:
            a, b = multiplier * z * ca, multiplier * sa
            for u, t in phase:
                x = (v * z * u - a) / s
                hi = (v * t - b) / (s * sqrt(2))
                lo = (-v * t - b) / (s * sqrt(2))
                terms += t * exp(-0.5 * x * x) * (erf(hi) - erf(lo))
        weight = 1 if i in (0, steps) else 4 if i % 2 else 2
        score += (
            weight
            * terms
            * pi
            * v
            * z
            / (s * sqrt(2 * pi) * 2 * (order // 4) * (order // 2))
        )
    return 1 - score / (3 * steps)


def table():
    return [
        [round(clean(d * sqrt(1 + i / 1000)), 8) for d in (1.0, 1.15)]
        for i in range(-20, 21)
    ]


def verify():
    require(
        diagram() == (ROOT / "geometry.svg").read_text(encoding="utf-8"),
        "changed illustration",
    )
    t = table()
    s = (ROOT / "motion.html").read_text(encoding="utf-8")
    require(
        "const means=" + json.dumps(t, separators=(",", ":")) + ";" in s,
        "changed table",
    )
    for i in (-20, -5, 0, 5, 20):
        for j, d in enumerate((1.0, 1.15)):
            require(
                abs(clean(d * sqrt(1 + i / 1000), 128, 32) - t[i + 20][j]) < 2e-6,
                "display integration",
            )
    return t[20]


if __name__ == "__main__":
    if sys.argv[1:] == ["--svg"]:
        sys.stdout.buffer.write(diagram().encode("utf-8"))
    elif sys.argv[1:] == ["--table"]:
        print(json.dumps(table(), separators=(",", ":")))
    else:
        print("Checked geometry and mass settings", verify())
