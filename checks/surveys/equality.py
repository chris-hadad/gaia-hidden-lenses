"""Fixed spans and independent tokenization. No membership or field serialization."""

from decimal import Decimal
import io
import re
import numpy as np

from common import require
from readers import COUNT, HD, NPZ, authenticate, first_matrix, second_matrix, discreet

HEADER = b"VARNAMES: CID IDSURVEY zHD zCMB zHEL MU mb_corr MUERR MUERR_VPEC"
ENDS = (3, 19, 28, 36, 44, 52, 61, 70, 78, 89)
PATTERNS = (
    rb"SN:",
    rb"[a-zA-Z0-9_+.:/-]{1,15}",
    rb"[1-9][0-9]{0,2}",
    rb"\d\.\d{5}",
    rb"\d\.\d{5}",
    rb"\d\.\d{5}",
    rb"\d{2}\.\d{5}",
    rb"\d{1,2}\.\d{5}",
    rb"\d\.\d{5}",
    rb"\d\.\d{5}",
)
MISSING = {
    b"-",
    b"?",
    b"NA",
    b"N/A",
    b"NULL",
    b"NAN",
    b"NONE",
    b"0",
    b"-9",
    b"-99",
    b"-999",
}


@discreet
def by_span(b, n):
    rows = b.split(b"\n")
    require(
        len(rows) == 12 + n
        and rows.pop() == b""
        and all(s.startswith(b"#") for s in rows[:10])
        and rows[10].split() == HEADER.split(),
        "header",
    )
    raw = []
    for line in rows[11:]:
        require(len(line) == 89, "record length")
        parts = []
        for start, end, pat in zip((0, *ENDS[:-1]), ENDS, PATTERNS, strict=True):
            field = line[start:end]
            require(not start or field.startswith(b" "), "separator")
            token = field.lstrip(b" ")
            require(re.fullmatch(pat, token), "field grammar")
            parts.append(token)
        require(parts[1].upper() not in MISSING, "candidate")
        raw.append((parts[1], parts[2], parts[3], parts[5]))
    ids, labels = {}, {}
    return [
        (ids.setdefault(k, len(ids)), labels.setdefault(g, len(labels)), z, h)
        for k, g, z, h in raw
    ]


def partition(words):
    # Adjacent equality in lexicographic order. Return original first-occurrence order.
    order = sorted(range(len(words)), key=words.__getitem__)
    runs = []
    for j in order:
        if not runs or words[j] != words[runs[-1][0]]:
            runs.append([])
        runs[-1].append(j)
    codes = [None] * len(words)
    for i, block in enumerate(sorted(runs, key=min)):
        for j in block:
            codes[j] = i
    return codes


@discreet
def by_tokens(b, n):
    f = io.BytesIO(b)
    for _ in range(10):
        require(f.readline().startswith(b"#"), "prefix")
    require(
        re.sub(rb" +", b" ", f.readline().strip())
        == b"VARNAMES: CID IDSURVEY zHD zCMB zHEL MU mb_corr MUERR MUERR_VPEC",
        "columns",
    )
    names, labels, frames = [], [], []
    for line in f:
        require(re.fullmatch(rb"[ -~]{89}\n", line), "layout")
        m = list(re.finditer(rb"[^ ]+", line[:-1]))
        require(
            tuple(x.end() for x in m) == (3, 19, 28, 36, 44, 52, 61, 70, 78, 89),
            "positions",
        )
        w = line.split()
        require(
            w[0] == b"SN:"
            and re.fullmatch(rb"[-A-Za-z0-9_+.:/]{1,15}", w[1])
            and w[1].upper() not in MISSING
            and w[2].isdigit()
            and len(w[2]) <= 3
            and not w[2].startswith(b"0"),
            "label",
        )
        for j in range(3, 10):
            a, point, c = w[j].partition(b".")
            widths = {6: (2,), 7: (1, 2)}.get(j, (1,))
            require(
                point
                and len(a) in widths
                and len(c) == 5
                and a.isdigit()
                and c.isdigit(),
                "syntax",
            )
        names.append(w[1])
        labels.append(w[2])
        frames.append((w[3], w[5]))
    require(len(names) == n, "count")
    return [
        (k, g, *v)
        for k, g, v in zip(partition(names), partition(labels), frames, strict=True)
    ]


@discreet
def table(b, n=COUNT):
    left = by_span(b, n)
    right = by_tokens(b, n)
    require(left == right and n > 0, "projection agreement")
    # Check both redshift fields per repeated key before converting even those two.
    seen = {}
    for k, _, z, h in left:
        require(seen.setdefault(k, (z, h)) == (z, h), "ambiguous key")
    keys, groups, z, h = zip(*left, strict=True)
    return (
        np.array(keys),
        np.array(groups),
        [Decimal(v.decode("ascii")) for v in z],
        [Decimal(v.decode("ascii")) for v in h],
    )


def project(b, f):
    authenticate(HD, b)
    authenticate(NPZ, f)
    p = first_matrix(f)
    require(np.array_equal(p, second_matrix(f)), "triangle mismatch")
    keys, groups, z, h = table(b)
    require(
        all(
            0 < a <= Decimal("2.4") and abs(a - v) < Decimal(".05") and v > -1
            for a, v in zip(z, h, strict=True)
        ),
        "frames",
    )
    return keys, groups, z, h, p
