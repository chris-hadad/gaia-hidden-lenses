"""Offline line-profile illustration and four-date calculator inputs."""

from math import cos, exp, pi, sin, floor
import argparse
import json
from . import arc_price
from .common import require


def case(twin=True):
    a = (0.6 * 40**2) ** (1 / 3)
    K = 2 * pi * 4.74047 * a / 40
    k = 0.04 * 5.5 / (2 * 4.74047 * a * sin(5.5 * pi / 40))
    lo, hi = (0.70, 1.0) if twin else (0.0, 0.45)
    for _ in range(60):
        q = (lo + hi) / 2
        b = q / (1 + q) - q**4 / (1 + q**4)
        if (b < k) != twin:
            lo = q
        else:
            hi = q
    return q, k, K


def model(phase=0.0, sigma=2.25, bias=0.0, twin=True):
    q, k, K = case(twin)

    def read(deg):
        v = -0.98 * K * cos(pi * deg / 180.0)
        a = v * q / (1 + q) + bias
        b = a + 0.15 - v
        lo, hi = 0.0, 0.5
        for _ in range(56):
            w = (lo + hi) / 2
            if w < (1 - w) * q**3 * exp((2 * w - 1) * ((a - b) / (2 * sigma)) ** 2):
                lo = w
            else:
                hi = w
        return dict(primary=a, secondary=b, light=k * v, point=a + w * (b - a))

    return dict(q=q, k=k, area=q**3, first=read(phase), last=read(phase + 108.0))


def settings():
    angles = arc_price.evaluate()["rows"]
    return [
        [
            r["noise"]["interval"],
            round(1000 * r["noise"]["mas"]),
            r["net"],
            r["noise"]["leakage_sd"] * 1000,
        ]
        for r in angles
    ]


def series(r, k, x, sigma):
    return exp(-(((x - r["primary"]) / (2 * sigma)) ** 2)) + k * exp(
        -(((x - r["secondary"]) / (2 * sigma)) ** 2)
    )


def svg():
    m = model()
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 476" role="img" aria-labelledby="title desc">',
        '<title id="title">Two velocities from the same hidden pair</title>',
        '<desc id="desc">Two template overlap curves twelve years apart. The fitted peak moves by 2,879 meters per second. The velocity of the center of light changes by just 53 meters per second.</desc>',
        '<rect width="1040" height="476" fill="#f6f5ef" rx="18"/>',
        "<style>text{font-family:Arial,sans-serif;font-size:21px;fill:#17343b}.label{font-size:19px;font-weight:bold;letter-spacing:1.2px}.major{font-size:29px;font-weight:bold}.tick{font-size:17px;fill:#496468}.focus{fill:#9f391b}.sky{fill:#00675c}</style>",
        '<text x="34" y="47" class="major">One hidden orbit, two ways to read its motion</text>',
        '<text x="1006" y="46" text-anchor="end" class="tick">Illustration · artificial pair</text>',
        '<path d="M34 69H1006 M34 391H1006" stroke="#bbcbc6"/>',
    ]
    for i, row in enumerate((m["first"], m["last"])):
        left = 39 + 506 * i

        def xp(x):
            return left + 226 + x * 22.6

        def yp(x):
            return 308 - 82 * series(row, m["area"], x, 2.25)

        lines.append(
            f'<text x="{left}" y="108" class="label">{["FIRST SPECTRUM", "12 YEARS LATER"][i]}</text>'
        )
        lines.append(
            f'<rect x="{left}" y="126" width="452" height="182" fill="#fffefa" rx="6"/>'
        )
        for v in (-8, -4, 0, 4, 8):
            x = xp(v)
            lines.append(f'<path d="M{x:.1f} 131V313" stroke="#d6ddd9"/>')
            lines.append(
                f'<text x="{x:.1f}" y="336" text-anchor="middle" class="tick">{v}</text>'
            )
        lines.append(f'<path d="M{left} 308h452" stroke="#8ea19d"/>')
        curve = " ".join(f"{xp(j / 20):.2f},{yp(j / 20):.2f}" for j in range(-200, 201))
        lines.append(
            f'<path d="M{curve}" fill="none" stroke="#263f47" stroke-width="3.5"/>'
        )
        x = xp(row["light"])
        lines.append(
            f'<path d="M{x:.2f} 135V308" fill="none" stroke="#00675c" stroke-width="3.5" stroke-dasharray="6 6"/>'
        )
        x, y = xp(row["point"]), yp(row["point"])
        lines.append(
            f'<path d="M{x:.2f} {y:.2f}V308" stroke="#a23b1c" stroke-width="2"/>'
        )
        lines.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="7" fill="#a23b1c" stroke="#fffefa" stroke-width="2"/>'
        )
        lines.append(
            f'<text x="{left + 226}" y="369" text-anchor="middle" class="tick">Template velocity (km/s)</text>'
        )

    def dk(k):
        return floor((m["last"][k] - m["first"][k]) * 1.0e3 + 0.5)

    lines += [
        '<path d="M44 432h49" stroke="#00675c" stroke-width="4" stroke-dasharray="7 5"/>',
        f'<text x="108" y="439" class="sky">Light centroid changes by <tspan font-weight="bold">{dk("light"):,} m/s</tspan></text>',
        '<circle cx="571" cy="431" r="7" fill="#a23b1c"/>',
        f'<text x="592" y="439" class="focus">Fitted peak changes by <tspan font-weight="bold">{dk("point"):,} m/s</tspan></text>',
        "</svg>",
    ]
    return "\n".join(lines) + "\n"


def verify():
    from pathlib import Path

    root = Path(__file__).resolve().parents[2]
    require((root / "lines.svg").read_bytes() == svg().encode("utf-8"), "Line diagram")
    app = (root / "lines.html").read_text(encoding="utf-8")
    a = json.loads(app.split("const prices = ")[1].split(";")[0])
    b = settings()
    require(
        len(a) == 40
        and all(
            x[:2] == y[:2] and abs(x[2] - y[2]) < 1.0e-10 and abs(x[3] - y[3]) < 1.0e-10
            for x, y in zip(a, b, strict=True)
        ),
        "Cadence table",
    )
    m = model()
    require(
        abs(m["last"]["point"] - m["first"]["point"] - 2.8789718753) < 1.0e-7,
        "Fitted drift",
    )
    return len(a)


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    group = arg.add_mutually_exclusive_group(required=True)
    group.add_argument("--svg", action="store_true")
    group.add_argument("--table", action="store_true")
    a = arg.parse_args()
    if a.svg:
        import sys

        sys.stdout.buffer.write(svg().encode("utf-8"))
    else:
        print(json.dumps(settings(), separators=(",", ":")))
