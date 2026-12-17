"""Authenticated design-only projection of the unanchored public summary."""

from decimal import Decimal
import hashlib
import io
import re
import struct
import zipfile

import numpy as np

from common import require, sha

COUNT = 2884
HD = "Unite_COSMO_HD.txt"
NPZ = "Unite_COSMO_covtot_inv_000.npz"
OBJECTS = {
    HD: (260115, "3aa7b57a36eaadf173de00105a05638651351b5e"),
    NPZ: (33281874, "39f747e3e56f287aca9586fb58366cfd6eff7b70"),
}


def authenticate(name, data):
    length, key = OBJECTS[name]
    require(
        len(data) == length
        and hashlib.sha1(b"blob %d\0" % length + data).hexdigest() == key,
        "source identity",
    )
    return sha(data)


def discreet(f):
    """No exception context, source text, identifier or table token to the caller."""

    def wrapped(*args, **kw):
        try:
            return f(*args, **kw)
        except Exception:
            pass
        raise ValueError("projection held at " + f.__name__)

    return wrapped


def members(b, n):
    # Two stored arrays in the issuer's order. No extraction or pickled content.
    with zipfile.ZipFile(io.BytesIO(b)) as archive:
        entries = archive.infolist()
        require(
            not archive.comment
            and len(entries) == 2
            and len(set(archive.namelist())) == 2
            and len(b) < 34 << 20,
            "zip roster",
        )
        end = 0
        out = []
        for info, size in zip(entries, [8, 4 * n * (n + 1)], strict=True):
            require(
                re.fullmatch(r"[a-zA-Z_][a-zA-Z0-9_]{0,39}\.npy", info.filename)
                and info.orig_filename == info.filename
                and not info.flag_bits
                and info.header_offset == end
                and info.compress_type == zipfile.ZIP_STORED
                and not info.comment
                and info.compress_size == info.file_size
                and size <= info.file_size <= size + 512,
                "stored array",
            )
            k, extra = struct.unpack_from("<HH", b, end + 26)
            start = end + 30 + k + extra
            end = start + info.file_size
            require(
                b[start : start + 6] == b"\x93NUMPY" and end <= archive.start_dir,
                "bounds",
            )
            body = archive.read(info)
            require(body == b[start:end] and len(body) == info.file_size, "member")
            out.append(body)
        require(end == archive.start_dir and b[-22:-18] == b"PK\x05\x06", "zip end")
    return out


def payloads(b, n):
    a, d = members(b, n)
    for j, arr in enumerate((a, d)):
        require(arr[:8] == b"\x93NUMPY\x01\x00", "array version")
        offset = 10 + int.from_bytes(arr[8:10], "little")
        require(offset <= 512 and offset % 16 == 0, "header size")
        head = arr[10:offset]
        count = n * (n + 1) // 2
        options = (
            [(b"<i8", b"()"), (b"<i8", b"(1,)"), (b"<i4", b"()"), (b"<i4", b"(1,)")]
            if j == 0
            else [(b"<f8", b"(%d,)" % count)]
        )
        matches = [
            ty
            for ty, shape in options
            if head.rstrip(b" \n")
            == b"{'descr': '"
            + ty
            + b"', 'fortran_order': False, 'shape': "
            + shape
            + b", }"
        ]
        require(len(matches) == 1, "layout")
        if not j:
            require(
                len(arr) - offset == int(chr(matches[0][-1]))
                and int.from_bytes(arr[offset:], "little", signed=True) == n,
                "dimension",
            )
        else:
            require(len(arr) - offset == count * 8, "precision length")
    return a, d, offset


@discreet
def first_matrix(b, n=COUNT):
    a, d, offset = payloads(b, n)
    flat = np.frombuffer(d, dtype="<f8", offset=offset)
    require(np.isfinite(flat).all(), "nonfinite")
    p = np.empty((n, n))
    i, j = np.triu_indices(n)
    p[i, j] = flat
    p[j, i] = flat
    return p


@discreet
def second_matrix(b, n=COUNT):
    a, d, _ = payloads(b, n)

    def read(b):
        return np.load(io.BytesIO(b), allow_pickle=False, max_header_size=512)

    require(read(a).item() == n, "row count")
    x = read(d)
    require(
        x.shape == (n * (n + 1) // 2,)
        and x.dtype == np.dtype("<f8")
        and np.isfinite(x).all(),
        "length",
    )
    p = np.empty((n, n))
    for i in range(n):
        start = n * i - i * (i - 1) // 2
        p[i, i:] = p[i:, i] = x[start : start + n - i]
    return p


def masks(z):
    ok = np.array([0 < v <= Decimal("2.4") for v in z])
    return dict(
        all=ok,
        near=ok & np.array([v > Decimal(".0233") for v in z]),
        middle=ok & np.array([v > Decimal(".10") for v in z]),
        low=ok & np.array([v < Decimal(".85") for v in z]),
    )


def first_eligible(ids, keep):
    out = keep.copy()
    used = set()
    for i in np.flatnonzero(keep):
        out[i] = ids[i] not in used
        used.add(ids[i])
    return out


def rounded_masks(z):
    # Extreme, label-preserving reassignments at half the final printed place.
    # Keep the same predictions. No shift of redshift or rebiasing.
    unit = [Decimal(5).scaleb(t.as_tuple().exponent - 1) for t in z]
    out = {}
    base = masks(z)["all"]
    for sign in (-1, 1):
        comparison = masks([v + sign * u for v, u in zip(z, unit, strict=True)])
        out[sign] = {name: k & base for name, k in comparison.items()}
    return out
