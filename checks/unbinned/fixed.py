"""Exact text layout for the two authorized frames and ephemeral equality groups."""

from decimal import Decimal
import hashlib
import io
import re
from common import require
from readers import COUNT, HD, NPZ, authenticate, first_matrix, second_matrix, discreet
import numpy as np

HEADER = b"VARNAMES: CID IDSURVEY zHD zCMB zHEL MU mb_corr MUERR MUERR_VPEC"
ENDS = (3, 19, 28, 36, 44, 52, 61, 70, 78, 89)
PATTERNS = (
    rb"SN:",
    rb"[a-zA-Z0-9_+.:/-]{1,15}",
    rb"\d{1,3}",
    rb"\d\.\d{5}",
    rb"\d\.\d{5}",
    rb"\d\.\d{5}",
    rb"\d{2}\.\d{5}",
    rb"\d{1,2}\.\d{5}",
    rb"\d\.\d{5}",
    rb"\d\.\d{5}",
)


def to_numbers(tokens):
    # No field except the two frames reaches a numerical decoder.
    out = []
    seen = {}
    for digest, z, h in tokens:
        group = seen.setdefault(digest, len(seen))
        out.append((group, Decimal(z.decode("ascii")), Decimal(h.decode("ascii"))))
    return out


@discreet
def by_span(b, n=COUNT):
    rows = b.split(b"\n")
    require(
        len(rows) == 12 + n
        and rows.pop() == b""
        and all(s.startswith(b"#") for s in rows[:10])
        and rows[10].split() == HEADER.split(),
        "header",
    )
    out = []
    for line in rows[11:]:
        require(len(line) == 89, "record length")
        parts = []
        for start, end, pat in zip((0, *ENDS[:-1]), ENDS, PATTERNS, strict=True):
            field = line[start:end]
            require(not start or field.startswith(b" "), "separator")
            token = field.lstrip(b" ")
            require(re.fullmatch(pat, token), "field grammar")
            parts.append(token)
        out.append((hashlib.sha256(parts[1]).digest(), parts[3], parts[5]))
    return to_numbers(out)


@discreet
def by_tokens(b, n=COUNT):
    stream = io.BytesIO(b)
    for _ in range(10):
        require(stream.readline().startswith(b"#"), "prefix")
    require(re.sub(rb" +", b" ", stream.readline().strip()) == HEADER, "columns")
    labels = {}
    records = []
    for line in stream:
        require(
            len(line) == 90
            and line.endswith(b"\n")
            and re.fullmatch(rb"[ -~]{89}", line[:-1]),
            "length",
        )
        matches = list(re.finditer(rb"[^ ]+", line[:-1]))
        require(
            tuple(p.end() for p in matches) == (3, 19, 28, 36, 44, 52, 61, 70, 78, 89),
            "positions",
        )
        words = line.split()
        require(
            len(words) == 10
            and words[0] == b"SN:"
            and re.fullmatch(rb"[-A-Za-z0-9_+.:/]{1,15}", words[1])
            and re.fullmatch(rb"[0-9]{1,3}", words[2]),
            "label",
        )
        for j in range(3, 10):
            a, point, c = words[j].partition(b".")
            widths = {6: (2,), 7: (1, 2)}.get(j, (1,))
            require(
                point
                and len(a) in widths
                and len(c) == 5
                and a.isdigit()
                and c.isdigit(),
                "syntax",
            )
        key = hashlib.blake2b(words[1]).digest()
        records.append((labels.setdefault(key, len(labels)), words[3], words[5]))
    require(len(records) == n, "row count")
    return [(k, Decimal(a.decode()), Decimal(h.decode())) for k, a, h in records]


def project(b, f):
    authenticate(HD, b)
    authenticate(NPZ, f)
    rows = by_span(b)
    require(rows == by_tokens(b), "order or identity")
    p = first_matrix(f)
    require(np.array_equal(p, second_matrix(f)), "triangle mismatch")
    groups, z, h = map(list, zip(*rows, strict=True))
    require(
        all(abs(a - b) < Decimal(".05") and b > -1 for a, b in zip(z, h, strict=True)),
        "frames",
    )
    return groups, z, h, p
