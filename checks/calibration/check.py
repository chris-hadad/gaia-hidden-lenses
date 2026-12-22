"""Check an all-colour interval by exact root counting, then audit aggregate arithmetic."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PIN = "fe319a3566bf945a8d2092063dcac0f3025c8838c256f29fd4de87a2b8118e3a"
NORMAL = Q("1.959963985")


def require(test, message):
    if not test:
        raise ValueError(message)


def trim(p):
    a = list(map(Q, p))
    while a and not a[-1]:
        a.pop()
    return a


def multiply(a, b):
    result = [Q(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i + j] += u * v
    return result


def minus(a, b, factor=1):
    p = list(a) + [Q(0)] * max(0, len(b) - len(a))
    for j, v in enumerate(b):
        p[j] -= factor * v
    return p


def value(p, x):
    result = Q(0)
    for t in reversed(p):
        result = result * x + t
    return result


def positive(p):
    """Strict positivity everywhere on the closed interval [-1,1].

    Positive endpoints are required. Any interior root, even a tangent
    contact, rules out strict positivity. Descending polynomial degrees
    in the Sturm chain make the test finite.
    """
    a = trim(p)
    if min(value(a, -1), value(a, 1)) <= 0:
        return False
    chain = [a]
    b = [j * a[j] for j in range(1, len(a))]
    while b:
        chain.append(b)
        while len(a) >= len(b):
            a = trim(minus(a, [Q(0)] * (len(a) - len(b)) + b, a[-1] / b[-1]))
        a, b = b, [-t for t in a]

    def variations(x):
        signs = [value(g, x) for g in chain]
        signs = [s > 0 for s in signs if s]
        return sum(u != v for u, v in zip(signs, signs[1:]))

    return variations(-1) == variations(1)


def misses(row, half_width):
    """True only when neither prediction can cover, at any allowed colour.

    row = r, s, q0, q1, q2, l0, l1, a0, a1 as defined in COVERAGE.md.
    Supply decimal strings or Fractions to avoid input rounding.
    """
    r, s, q0, q1, q2, l0, l1, a0, a1 = map(Q, row)
    z = Q(half_width)
    q, held, score = [q0, q1, q2], [l0, l1], [a0, a1]
    require(s > 0 and z > 0 and positive(q), "Expected a supported prediction")
    if abs(r) <= z * s:
        return False
    top = minus([r * t for t in q], multiply(held, score))
    variance = minus([s * s * t for t in q], multiply(held, held), -1)
    poly = minus(multiply(top, top), multiply(q, variance), z * z)
    return positive(poly)


def example(residual):
    return [residual, 1, 1, 0, 1, 1, 0, 0, 4]


def read():
    raw = Path(__file__).with_name("counts.json").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == PIN, "Unexpected aggregate file")
    book = json.loads(raw)
    grid = list(map(Q, book["scales"]))
    require(sorted(set(grid)) == grid, "Repeated or disordered scales")
    for block in book["groups"].values():
        n = block["visits"]
        for name in ("plain", "best", "tail"):
            values = block[name]
            require(
                len(values) == len(grid)
                and all(type(k) is int and 0 <= k <= n for k in values)
                and sorted(values, reverse=True) == values,
                "Invalid cell",
            )
        require(
            all(
                a >= b >= c
                for a, b, c in zip(block["plain"], block["best"], block["tail"])
            ),
            "An extra choice cannot hurt",
        )
    return book


def diagram(book):
    """A static plot of measured counts. No inference between price points."""
    b = book["groups"]["all"]
    n = b["visits"]
    target = n // 20
    i = book["scales"].index("1.10")
    plain, best = b["plain"][i], b["best"][i]

    def axis(v):
        return 254 + v * 0.92

    limit = axis(target)
    return f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 448" role="img" aria-labelledby="title desc">
<title id="title">How many held positions fall outside the interval?</title>
<desc id="desc">Among {n:,} positions at an error scale of 1.10, {plain} miss without the correction. With hindsight, {best} still miss. The limit for 95 percent coverage is {target}.</desc>
<rect width="980" height="448" rx="14" fill="#f8f7f2"/>
<g font-family="Arial, Helvetica, sans-serif" fill="#163650">
<text x="40" y="55" font-size="32" font-weight="700">Even the best choice misses {best} positions</text>
<text x="42" y="94" font-size="21">Gaia DR4  /  {n:,} held visits  /  10% wider error scale</text>
<g font-size="23" font-weight="600">
<text x="42" y="182">No correction</text>
<text x="42" y="270">With hindsight</text>
</g>
<rect x="254" y="145" width="{plain * 0.92:.2f}" height="54" rx="3" fill="#365e78"/>
<rect x="254" y="233" width="{best * 0.92:.2f}" height="54" rx="3" fill="#006e62"/>
<g font-size="28" font-weight="700" text-anchor="end" fill="#ffffff">
<text x="{axis(plain) - 14:.2f}" y="182">{plain}</text>
<text x="{axis(best) - 14:.2f}" y="270">{best}</text>
</g>
<path d="M{limit:.2f} 129 V315" stroke="#ffffff" stroke-width="6"/>
<path d="M{limit:.2f} 129 V315" stroke="#b04a22" stroke-width="3" stroke-dasharray="8 5"/>
<g stroke="#b04a22" stroke-width="2" fill="none">
<path d="M{limit:.2f} 306 v12 H{axis(best):.2f} v-12"/>
</g>
<text x="{(limit + axis(best)) / 2:.2f}" y="351" font-size="21" font-weight="700" fill="#a33b19" text-anchor="middle">{best - target} over budget</text>
<path d="M42 380 H938" stroke="#b7c4c5"/>
<text x="42" y="418" font-size="22">To cover 95% of visits, at most <tspan font-weight="700" fill="#a33b19">{target}</tspan> can miss.</text>
</g></svg>
'''


def check():
    price = NORMAL * Q("1.10")
    require(
        not misses(example("4.675"), price) and misses(example("4.7"), price),
        "Artificial example",
    )
    book = read()
    require(
        (ROOT / "calibration.svg").read_bytes() == diagram(book).encode(),
        "Figure differs",
    )
    page = (ROOT / "calibration.html").read_text(encoding="utf-8")
    data = page.split('<script type="application/json" id="evidence">')[1].split(
        "</script>"
    )[0]
    require(json.loads(data) == book, "Interactive counts differ")
    for name, row in book["groups"].items():
        limit = row["visits"] // 20
        at = book["scales"].index("1.10")
        missed = row["best"][at]
        print(
            f"{name}  {missed} of {row['visits']} still miss  |  allowed {limit}  |  excess {missed - limit}"
        )
    b = book["groups"]["all"]
    require(b["best"][3] > b["visits"] // 20 >= b["best"][4], "Coverage crossing")
    print("95% crossing for the hindsight choice is above 1.386 and at most 1.387.")


if __name__ == "__main__":
    check()
