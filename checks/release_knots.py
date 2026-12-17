"""The authenticated Union3.1 schema. No magnitude value is returned or converted."""

from decimal import Decimal as D
import hashlib
import math
import re
import struct

from analytic import require


def sha(b):
    return hashlib.sha256(b).hexdigest()


N = 22
REV = "850dab25cead339ba6c5355abca96529697b59a2"
ROOT = "7a8619e03c63df3e1c3475bc7fa71ddfc97ecd77"
PRODUCT = {
    "mu_binned.ecsv": (13311, "a39020be8eab4375a0620ab276053d72e4646657"),
    "mu_mat.fits": (8640, "ef20b01ff835857f88de4ef77e39320bdf874169"),
}


def authenticated(b, length, key):
    require(
        len(b) == length and hashlib.sha1(b"blob %d\0" % length + b).hexdigest() == key,
        "wrong source revision",
    )
    return sha(b)


def fits_shape(b):
    require(len(b) == 8640 and b.startswith(b"SIMPLE  ="), "FITS size or signature")
    cards = {}
    for j in range(0, 2880, 80):
        card = b[j : j + 80]
        k = card[:8].strip()
        if k == b"END":
            require(not b[j + 80 : 2880].strip(b" "), "extra header")
            break
        if k in (
            b"SIMPLE",
            b"BITPIX",
            b"NAXIS",
            b"NAXIS1",
            b"NAXIS2",
            b"BSCALE",
            b"BZERO",
            b"BLANK",
        ):
            require(k not in cards and card[8:10] == b"= ", "header")
            cards[k] = card[10:].split(b"/")[0].strip()
    else:
        raise ValueError("missing END")
    require(
        cards
        == {
            b"SIMPLE": b"T",
            b"BITPIX": b"-64",
            b"NAXIS": b"2",
            b"NAXIS1": b"23",
            b"NAXIS2": b"23",
        },
        "FITS layout or scaling",
    )
    require(not b[2880 + 8 * 23 * 23 :].strip(b"\0"), "extra HDU or invalid padding")


def fits(b):
    fits_shape(b)

    def at(i, j):
        require((i == 0 or j > 0) and 0 <= i <= N and 0 <= j <= N, "blocked coordinate")
        return struct.unpack_from(">d", b, 2880 + 8 * (23 * i + j))[0]

    require(at(0, 0) == 0, "corner")
    z = [at(0, j) for j in range(1, 23)]
    P = [[at(i, j) for j in range(1, 23)] for i in range(1, 23)]
    require(all(math.isfinite(t) for row in [z] + P for t in row), "nonfinite FITS")
    return z, P


def table_layout(b):
    require(b.startswith(b"# %ECSV ") and len(b) < 32768, "ECSV signature or size")
    headers = []
    body = b.splitlines()
    while body and body[0].startswith(b"#"):
        headers.append(body.pop(0))
    require(len(body) == N + 1, "row count")
    names = body.pop(0).split()
    require(
        len(set(names)) == len(names)
        and all(re.fullmatch(rb"[a-zA-Z][a-zA-Z0-9_]{0,35}", name) for name in names),
        "unrecognized header",
    )
    return headers, names, body


def number(token):
    require(
        re.fullmatch(rb"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d{1,3})?", token)
        and len(token) <= 32,
        "numeric field",
    )
    v = D(token.decode("ascii"))
    require(v.is_finite() and abs(v) < 100, "numeric bounds")
    return v


def ecsv(b):
    _, names, body = table_layout(b)
    require(
        len(names) >= 4
        and names[:2] == [b"z", b"mu"]
        and names[2] in (b"sigma", b"mu_err", b"sigma_mu"),
        "table columns",
    )
    vector = names[3:] in ([b"cov"], [b"covariance"])
    require(
        vector or names[3:] == [b"cov_%d" % j for j in range(N)], "covariance identity"
    )
    # Complete structural pass, including every component of every vector.
    # Never let a missing redshift shift an opaque token into the conversion path.
    rows = []
    for line in body:
        if vector:
            match = re.fullmatch(
                rb'([^\s",\[\]]+) [^\s",\[\]]+ ([^\s",\[\]]+) ("?)\[([^\[\]"]+)\]\3',
                line,
            )
            require(match is not None, "table fields or vector delimiters")
            z, sig, _, v = match.groups()
            parts = [s.strip() for s in v.split(b",")]
        else:
            fields = line.split(b" ")
            require(
                len(fields) == N + 3
                and all(fields)
                and not re.search(rb'[\t",\[\]]', line),
                "table fields",
            )
            z, sig, parts = fields[0], fields[2], fields[3:]
        require(
            len(parts) == N and all(re.fullmatch(rb"\S+", s) for s in parts),
            "covariance row",
        )
        rows.append((z, sig, parts))
    return (
        [number(z) for z, _, _ in rows],
        [number(sd) for _, sd, _ in rows],
        [[number(s) for s in r] for _, _, r in rows],
    )


RUN = "45227f563091366c38d382105aa062b1f786443f"
COLUMNS = b"z mu_residual mu_err covariance"
TYPES = [
    b"# - {name: z, datatype: float64}",
    b"# - {name: mu_residual, datatype: float64}",
    b"# - {name: mu_err, datatype: float64}",
    b"# - {name: covariance, datatype: string, subtype: 'float64[22]'}",
]
META = {
    "config": "union31_unity18_published_binnedMu.yml",
    "git_commit": RUN,
    "fit_model": "unity_1.8",
    "sampler": "numpyro",
    "cosmology_model": "binned_mu",
    "num_chains": "4",
    "warmup_iterations": "1000",
    "iterations": "5000",
    "n_draws_total": "20000",
    "n_sne": "2085",
    "distance_ladder_file": "None",
}


def parse_table(b):
    header, names, rows = table_layout(b)
    require(
        header[3:7] == TYPES
        and names == COLUMNS.split()
        and b.splitlines()[len(header)] == COLUMNS,
        "versioned ECSV layout",
    )
    # Adapt only the authenticated label. The opaque second field stays in the same position.
    return ecsv(b"\n".join([*header, b"z mu mu_err covariance", *rows]))


def paired_header(b, f):
    head, _, _ = table_layout(b)

    def meta(key):
        table = [s for s in head if s.startswith(b"# - {" + key + b": ")]
        image = [
            s
            for s in (f[j : j + 80] for j in range(0, 2880, 80))
            if s.startswith(b"COMMENT " + key + b": ")
        ]
        require(len(table) == len(image) == 1, "metadata membership")
        v = table[0].split(b": ", 1)[1].removesuffix(b"}").strip(b"'")
        require(v == image[0].split(b": ", 1)[1].rstrip(), "different runs")
        return v

    require(
        all(meta(k.encode()) == v.encode() for k, v in META.items()), "run identity"
    )
    require(re.fullmatch(rb"\d+", meta(b"sampling_seed")) is not None, "run token")
    require(
        b"INVERSE covariance" in f[7 * 80 : 8 * 80]
        and b"FlatLambdaCDM(H0=70, Om0=0.3)" in f[9 * 80 : 10 * 80]
        and b"free magnitude offset" in f[12 * 80 : 13 * 80],
        "conventions",
    )


def match(z, sig, C, y, P):
    require(
        len(z) == len(sig) == len(C) == len(y) == len(P) == N
        and all(len(r) == N for r in C + P),
        "dimensions",
    )
    require(
        all(t.is_finite() and t > 0 and float(t) == v for t, v in zip(z, y))
        and all(s < t for s, t in zip(z, z[1:])),
        "ordered redshifts",
    )
    require(
        all(C[i][j] == C[j][i] for i in range(N) for j in range(i)), "table symmetry"
    )
    require(
        all(
            t > 0 and abs(t * t - C[i][i]) <= D("1e-14") * C[i][i]
            for i, t in enumerate(sig)
        ),
        "SDs",
    )
    require(all(math.isfinite(t) for r in P for t in r), "precision entries")
    keep = [i for i, v in enumerate(z) if v <= D("2.4")]
    require(len(keep) >= 4, "inadequate span")
    return keep


def project(b, f):
    pins = [
        authenticated(s, *meta)
        for s, meta in zip((b, f), PRODUCT.values(), strict=True)
    ]
    paired_header(b, f)
    z, sig, C = parse_table(b)
    y, P = fits(f)
    keep = match(z, sig, C, y, P)
    return z, sig, C, P, keep, pins
