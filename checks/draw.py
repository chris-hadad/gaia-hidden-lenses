"""Build the figure and check the plotted values against the pixel model."""

from hashlib import sha256
import json
from pathlib import Path
from math import isfinite, sqrt

from three_orbits import DAYS, check, measurements

ROOT = Path(__file__).resolve().parents[1]
MIXED = {-56, -54, -52, -48, -2, 2, 4, 6}
DISPLAY_PIN = "575025211e96462118748bd17c5f1eb7c8c906ad77c63397776ddcfe1778adba"
TOLERANCE = 1.5e-9


def records():
    return [[d, a, b, c] for d, (a, b, c) in zip(DAYS, measurements(), strict=True)]


def verify_page(page, rows):
    prefix = "const nights = "
    check(
        page.count(prefix) == 1 and page.count("const nights =") == 1,
        "different plotted data",
    )
    token, end, _ = page.split(prefix, 1)[1].partition(";")
    check(
        end and sha256(token.encode("utf-8")).hexdigest() == DISPLAY_PIN,
        "different plotted data",
    )
    original = json.loads(token)
    check(len(original) == len(rows) == 43, "incomplete calendar")
    for day, expected, actual in zip(DAYS, original, rows, strict=True):
        check(
            len(expected) == len(actual) == 4 and expected[0] == actual[0] == day,
            "wrong date",
        )
        check(
            all(
                isfinite(x) and abs(x - y) <= TOLERANCE
                for x, y in zip(actual[1:], expected[1:], strict=True)
            ),
            "nightly values differ",
        )
    check(
        "<script src" not in page and "https:" not in page and "http:" not in page,
        "offline page should be self-contained",
    )
    return original


def svg(rows):
    a, b = "#00675e", "#aa3920"

    def X(day):
        return 93.0 + (day + 60) * 7.25

    def Y(y):
        return 344.0 - y * 122

    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="500" viewBox="0 0 1060 500" role="img" aria-labelledby="t d">',
        '<title id="t">Which nights distinguish each orbit?</title>',
        '<desc id="d">Separation from the reference in noise units for each night. A is strong early. B peaks near day zero. Eight selected dates span both periods.</desc>',
        '<rect width="1060" height="500" fill="#f7f6f1" rx="16"/>',
        '<g font-family="system-ui,sans-serif" fill="#162e3c">',
        '<text x="36" y="44" font-size="27" font-weight="700">How much can one night tell us?</text>',
        '<text x="37" y="77" font-size="19">Distance from the reference image, in noise units</text>',
        f'<circle cx="710" cy="43" r="6.5" fill="{a}"/><text x="727" y="50" font-size="20">Orbit A</text>',
        f'<path d="M865 35l8 8-8 8-8-8z" fill="{b}"/><text x="882" y="50" font-size="20">Orbit B</text>',
    ]
    for lo, hi in [(-57.5, -46.5), (-3.5, 7.5)]:
        parts.append(
            f'<rect x="{X(lo)}" y="100" width="{X(hi) - X(lo)}" height="318" fill="#e6e6d7"/>'
        )
    for v in [0, 0.5, 1, 1.5, 2]:
        parts.append(f'<path d="M93 {Y(v)}H963" stroke="#bcc6c4"/>')
        parts.append(
            f'<text x="76" y="{Y(v) + 6}" text-anchor="end" font-size="18">{v:g}</text>'
        )
    for day in [-60, -40, -20, 0, 20, 40, 60]:
        text = str(day).replace("-", "−")
        parts.append(
            f'<text x="{X(day)}" y="377" text-anchor="middle" font-size="17">{text}</text>'
        )
    for i, color in [(1, a), (2, b)]:
        for row in rows:
            x, y = X(row[0]), Y(sqrt(row[i]))
            if i == 1:
                parts.append(
                    f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.6" fill="{color}"/>'
                )
            else:
                parts.append(
                    f'<path d="M{x:.2f} {y - 7:.2f}l7 7-7 7-7-7z" fill="{color}"/>'
                )
    for day, *_ in rows:
        chosen = day in MIXED
        parts.append(
            f'<rect x="{X(day) - 4}" y="{396 if chosen else 401}" width="8" height="{20 if chosen else 10}" rx="1" fill="{"#172e3d" if chosen else "#b1bcbd"}"/>'
        )
    parts.extend(
        [
            '<text x="528" y="450" font-size="19" text-anchor="middle">Days from the middle of the season</text>',
            '<text x="528" y="479" font-size="17" text-anchor="middle">Dark bars mark a fixed choice of eight nights. All 43 dates are artificial.</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(parts) + "\n"


if __name__ == "__main__":
    import sys

    rows = verify_page((ROOT / "nights.html").read_text(encoding="utf-8"), records())
    sys.stdout.buffer.write(svg(rows).encode("utf-8"))
