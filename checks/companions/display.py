"""Rebuild the one-sided power graphic and the interactive reader's numbers."""

import json
import math
from pathlib import Path
import sys
from . import evidence, anchor

ROOT = Path(__file__).resolve().parents[2]


def settings():
    data = evidence.data("results")
    scores = evidence.data("choices")
    null, target = evidence.independent(data["independent"])
    budget = evidence.reference(scores, data["reference"])
    power = anchor.price(160, 450, 152, budget)["conditional"]
    occurrence = [[sum(row) for row in law] for law in scores["hidden"]]
    return dict(
        null=null,
        target=target,
        h2=evidence.distance(data["stages"]),
        conditional=power,
        occurrence=occurrence,
    )


def diagram():
    n = evidence.check()
    rows = [
        ("First survey", "Independent companions", n["independent"][1], True),
        ("First survey", "Companions tied to wide orbits", n["ceiling"], False),
        (
            "With five new readings",
            "A separate reference group",
            n["corrected"]["including_loss"],
            True,
        ),
    ]
    lines = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 474" role="img" aria-labelledby="title desc">
<title id="title">Three bounds on the chance of detecting faster orbits</title>
<desc id="desc">At 800 independent pairs, at least 82.98 percent with independent companions. At most 73.85 percent against a coupled population. At least 83.55 percent with new measurements under the stated follow-up model.</desc>
<rect width="1040" height="474" rx="18" fill="#f6f5ef"/>
<style>text{font-family:Arial,sans-serif;fill:#172f35} .small{font-size:19px;fill:#485f60} .name{font-size:23px;font-weight:bold} .result{font-size:22px;font-weight:bold} .key{font-size:17px;font-weight:bold;letter-spacing:1.5px}</style>
<text x="38" y="50" style="font-size:30px;font-weight:bold">800 wide pairs</text>
<text x="1002" y="48" class="small" text-anchor="end">15% faster orbits · 1% false-alarm limit</text>
<path d="M38 76H1002M38 399H1002" fill="none" stroke="#bbc9c4"/>
<text class="key" x="38" y="108">MEASUREMENT</text>
<text class="key" x="807" y="108">POWER</text>"""
    ]
    for i in (60, 70, 80, 90, 100):
        x = 402 + 9 * i - 540
        lines.append(
            f'<text x="{x}" y="108" class="small" text-anchor="middle">{i}%</text>'
        )
        lines.append(
            f'<path d="M{x} 122V381" stroke="{("#34575c" if i == 80 else "#cfdbd7")}" stroke-dasharray="{("5 5" if i == 80 else "0")}" stroke-width="2"/>'
        )
    for i, (title, desc, val, lower) in enumerate(rows):
        y = 158 + 94 * i
        x = 402 + 900 * (val - 0.60)
        c = "#00675c" if lower else "#a43d19"
        sign = 1 if lower else -1
        stop = 760 if lower else 404
        num = (math.floor(val * 10000) if lower else math.ceil(val * 10000)) / 100
        word = "At least" if lower else "At most"
        lines.append(f'''<g>
<text x="38" y="{y - 2}" class="name">{title}</text>
<text x="38" y="{y + 25}" class="small">{desc}</text>
<path d="M402 {y}H762" stroke="#b9ccc6" stroke-width="3"/>
<path d="M{x:.2f} {y}H{stop}m{-14 * sign} -9l{14 * sign} 9l{-14 * sign} 9" fill="none" stroke="{c}" stroke-width="6" stroke-linecap="round" stroke-linejoin="round"/>
<circle cx="{x:.2f}" cy="{y}" r="8" fill="{c}" stroke="#f6f5ef" stroke-width="2"/>
<text x="807" y="{y + 8}" style="fill:{c}" class="result">{word} {num:.2f}%</text>
</g>''')
    lines.append("""<text x="38" y="432" class="small">Arrows show which side of each bound remains possible. The dashed line marks 80%.</text>
<text x="38" y="457" class="small">Artificial populations. Follow-up includes missed visits and an unknown common offset.</text>
</svg>""")
    return "\n".join(lines) + "\n"


def script():
    return "const measured=" + json.dumps(settings(), separators=(",", ":")) + ";"


def verify():
    evidence.require(
        (ROOT / "comparison.svg").read_text(encoding="utf-8") == diagram(),
        "comparison graphic",
    )
    evidence.require(
        script() in (ROOT / "companions.html").read_text(encoding="utf-8"),
        "interactive inputs",
    )
    return len(settings()["occurrence"][0])


if __name__ == "__main__":
    if sys.argv[1:] == ["--svg"]:
        sys.stdout.buffer.write(diagram().encode("utf-8"))
    elif sys.argv[1:] == ["--table"]:
        print(script())
    else:
        print("Verified nodes per law", verify())
