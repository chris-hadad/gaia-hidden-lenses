"""A printed Table 4 experiment, plus optional, digest-checked v2.6 input.

Only redshift and quantity columns of the labels are used. No central value is parsed.
"""

import hashlib
from analytic import (
    D,
    ZERO,
    K,
    ONE,
    BGS,
    target_h,
    target_integral,
    ratio_extra,
    require,
    X,
)

# Independently transcribed Table 4, arXiv:2503.14738v3. SDs and correlations only.
PAPER = [
    ("LRG1", ".510", ".167", ".425", "-.459"),
    ("LRG2", ".706", ".177", ".330", "-.404"),
    ("LRG3+ELG1", ".934", ".152", ".193", "-.416"),
    ("ELG2", "1.321", ".318", ".221", "-.434"),
    ("QSO", "1.484", ".760", ".516", "-.500"),
    ("Lya", "2.330", ".531", ".101", "-.431"),
]
BGS_SD = D(".075")
ORDER = [(D(".295"), "DV_over_rs")] + [
    (D(z), name) for _, z, *_ in PAPER for name in ("DM_over_rs", "DH_over_rs")
]

PINS = {
    "mean": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}
FILES = {k: "desi_gaussian_bao_ALL_GCcomb_" + k + ".txt" for k in PINS}
_RELEASE = None


def check_blocks(C):
    require(len(C) == 13 and all(len(row) == 13 for row in C), "dimension")
    for i, row in enumerate(C):
        require(row[i] > 0, "variance")
        for j, v in enumerate(row):
            require(v.is_finite() and v == C[j][i], "symmetry")
            if i != j and (not min(i, j) or (i - 1) // 2 != (j - 1) // 2):
                require(v == 0, "cross-bin covariance")
    for i in range(1, 13, 2):
        u, v, c = C[i][i], C[i + 1][i + 1], C[i][i + 1]
        require(c < 0 and u * v > c * c, "pair signs or determinant")


def parse(order, cov):
    rows = [
        s.split()
        for s in order.decode("ascii").splitlines()
        if s.strip() and not s.lstrip().startswith("#")
    ]
    ids = [(D(z), kind) for z, _, kind in rows]
    require(
        len(ids) == len(ORDER) == len(set(ids)) and set(ids) == set(ORDER),
        "row identity",
    )
    p = [ids.index(t) for t in ORDER]
    require(p == list(range(11)) + [12, 11], "v2.6 label order")
    raw = [
        [D(x) for x in s.split()] for s in cov.decode("ascii").splitlines() if s.strip()
    ]
    check_blocks(raw)
    C = [[raw[i][j] for j in p] for i in p]
    # Swapping both axes preserves positive definiteness. Check the final
    # pair's scale independently against the two *different* paper errors.
    for j, row in enumerate(PAPER):
        for i, sd in enumerate(row[2:4], 1 + 2 * j):
            require(abs(C[i][i].sqrt() / D(sd) - 1) < D(".08"), "axis assignment")
    return C


def load(directory):
    global _RELEASE
    _RELEASE = None
    raw = {}
    for k, name in FILES.items():
        p = directory / name
        require(
            p.is_file() and p.stat().st_size < 8192,
            "expected small regular input " + name,
        )
        with p.open("rb") as stream:
            data = stream.read(8192)
        require(hashlib.sha256(data).hexdigest() == PINS[k], "wrong v2.6 file " + name)
        raw[k] = data
    _RELEASE = parse(raw["mean"], raw["cov"])


def covariance(which, bgs=False):
    require(which in ("paper", "release"), "unknown experiment")
    if which == "release":
        require(_RELEASE is not None, "supply the two original files with --release")
        C = _RELEASE
    else:
        C = [[ZERO] * 13 for _ in range(13)]
        C[0][0] = BGS_SD**2
        for j, (_, z, a, b, r) in enumerate(PAPER):
            require(X[j] == D(z) + 1, "redshift")
            i = 1 + 2 * j
            C[i][i] = D(a) ** 2
            C[i + 1][i + 1] = D(b) ** 2
            C[i][i + 1] = C[i + 1][i] = D(a) * D(b) * D(r)
        check_blocks(C)
    start = 0 if bgs else 1
    return [row[start:] for row in C[start:]]


def target(bgs=False):
    out = []
    if bgs:
        out.append(ratio_extra(BGS, target_integral(ONE, BGS), target_h(BGS)))
    for x in X:
        out.extend((K * target_integral(ONE, x), K * target_h(x)))
    return out
