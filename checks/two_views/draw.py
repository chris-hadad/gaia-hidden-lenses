"""Rebuild the printed chart or check the self-contained interactive reader."""

import json
import math
from pathlib import Path
import sys
from viewcheck import curve, evidence, recompute, require

ROOT = Path(__file__).resolve().parents[2]
VIEWS = ("overlap", "velocity", "crossing", "late")


def chart():
    case = evidence()["examples"]["overlap"]
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 624" width="1080" height="624" role="img" aria-labelledby="title description">',
        '<title id="title">Two simulated satellites catch both peaks</title>',
        '<desc id="description">The two magnification predictions differ. After fitting unknown light and drift, the two pairs of detector curves lie almost on top of each other. There is a break in the first observing window.</desc>',
        '<rect width="1080" height="624" rx="16" fill="#faf8f2"/>',
        '<g font-family="Arial, sans-serif" fill="#162e3a">',
    ]

    def text(x, y, words, size=17, color="#24404b", heavy=False, where="start"):
        out.append(
            f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{700 if heavy else 400}" text-anchor="{where}">{words}</text>'
        )

    def line(x, y, end, high, color, width=1, dash=""):
        out.append(
            f'<path d="M{x} {y}L{end} {high}" stroke="{color}" stroke-width="{width}"{dash}/>'
        )

    teal, red = "#007165", "#b44525"
    dash = ' stroke-dasharray="8 5"'
    text(36, 38, "A peak in both windows", 27, "#142f3b", True)
    line(582, 31, 627, 31, teal, 3)
    text(638, 37, "1.965 solar masses", 17, teal, True)
    line(816, 31, 861, 31, red, 3, dash)
    text(872, 37, "3.929 solar masses", 17, red, True)
    text(
        36,
        68,
        "One artificial 171-day event. Both models predict the same brightness from Earth.",
        18,
    )
    for col, (kind, label) in enumerate(
        [("k2", "K2-like window"), ("spitzer", "Spitzer-like window")]
    ):
        t, raw = curve(case, kind, calibrated=True)
        _, fit = curve(case, kind)
        x0 = 88 + 528 * col
        width = 421
        text(x0, 111, label, 21, "#142f3b", True)
        for row, records in enumerate((raw, fit)):
            top = 155 + 222 * row
            height = 137
            data = [
                [m[i][0] + (1 if not row else 6) for m in records] for i in range(2)
            ]
            low, high = (2, 8) if not row else (6, 11)
            require(
                min(map(min, data)) >= low and max(map(max, data)) <= high, "bounds"
            )

            def x(day):
                return x0 + width * (day - t[0]) / (t[-1] - t[0])

            def y(v):
                return top + height * (high - v) / (high - low)

            text(
                x0,
                top - 13,
                "Magnification"
                if not row
                else "Predicted flux after fitting light and drift",
                16,
            )
            for yy in [2, 4, 6, 8] if not row else [6, 8, 10, 11]:
                line(x0, y(yy), x0 + width, y(yy), "#d8dfda")
                text(x0 - 12, y(yy) + 5, str(yy), 15, where="end")
            for day in [-50, -30, -10, 10] if not col else [0, 10, 20, 29]:
                text(
                    x(day),
                    top + height + 23,
                    str(day).replace("-", "−"),
                    15,
                    where="middle",
                )
            if kind == "k2":
                for a, b in [(-33.06, -29.18), (-27.5, -26.5)]:
                    out.append(
                        f'<rect x="{x(a):.2f}" y="{top}" width="{x(b) - x(a):.2f}" height="{height}" fill="#dfdfd8" opacity=".8"/>'
                    )
            for i, ys in enumerate(data):
                d = []
                for j, day in enumerate(t):
                    jump = (
                        j == 0
                        or day - t[j - 1] > (0.15 if not col else 1.2)
                        or (row and not col and t[j - 1] <= 0 < day)
                    )
                    d.append(f"{'M' if jump else 'L'}{x(day):.2f} {y(ys[j]):.2f}")
                color = teal if not i else red
                out.append(
                    f'<path d="{"".join(d)}" stroke="{color}" stroke-width="{3.6 if not i else 2.7}" fill="none"{dash if i else ""}/>'
                )
                if col:
                    for j, day in enumerate(t):
                        out.append(
                            f'<circle cx="{x(day):.2f}" cy="{y(ys[j]):.2f}" r="{3.5 if not i else 2.3}" fill="{color}"/>'
                        )
        text(
            x0 + width / 2,
            565,
            "Day relative to the reference date",
            16,
            where="middle",
        )
    line(36, 582, 1044, 582, "#c6d3cf")
    text(
        36,
        608,
        "Flux is in reference source units. Curves connect neighbouring predictions. Gaps mark missing visits.",
        16,
    )
    return "\n".join(out + ["</g>", "</svg>", ""])


def model_data():
    cases = evidence()["examples"]
    output = {}
    for label in VIEWS:
        record = cases[label]
        known = recompute(record, calibrated=True)

        def series(v):
            return {k: round(n, 10) for k, n in v.items()}

        output[label] = dict(
            stars=record["stars"],
            response=record["response"],
            fitted=series(record["norm"]),
            known=series(known),
        )
    return output


def compare(a, b):
    require(a.keys() == b.keys(), "list of cases")
    for k, row in a.items():
        check = b[k]
        require(
            check.keys() == row.keys()
            and check["stars"] == row["stars"]
            and check["response"] == row["response"],
            "physical inputs",
        )
        for mode in ("known", "fitted"):
            require(
                check[mode].keys() == row[mode].keys()
                and all(
                    math.isclose(z, check[mode][key], abs_tol=2e-8)
                    for key, z in row[mode].items()
                ),
                "noise distances",
            )


def check():
    require(
        chart() == (ROOT / "two-views.svg").read_text(encoding="utf-8"),
        "printed figure changed",
    )
    page = (ROOT / "two-views.html").read_text(encoding="utf-8")
    marker = '<script type="application/json" id="cases">'
    require(page.count(marker) == 1, "embedded data")
    payload = json.loads(page.split(marker)[1].split("</script>")[0])
    compare(model_data(), payload)
    print("Verified the figure and all four interactive examples")


if __name__ == "__main__":
    if sys.argv[1:] == ["--svg"]:
        sys.stdout.buffer.write(chart().encode())
    elif sys.argv[1:] == ["--data"]:
        print(json.dumps(model_data(), separators=(",", ":"), sort_keys=True))
    else:
        require(sys.argv[1:] == [], "choose --data, --svg or no arguments")
        check()
