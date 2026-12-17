"""Local-only input and proposal checks."""

from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parents[2] / "proposals" / "surveys"
PINS = {
    "choices.json": "df35da1a912154cafcdf95aa635795079e9856e880acd390eba2be86f06cf55e",
    "edge.json": "a54cc17424d2e6767d700be903db4d4716ce179d93a0bd45fdb82f809b9781c0",
    "extremes.json": "fd2d2cd23950265f02703de7458eb3226845147ffbe90523d95c69cf1fabf70e",
    "polished.json": "4582cbb0c7ddfbfe2afea0c90a0300629f727e9f44cb3550315500abb50ba2ff",
    "priced.json": "da085b10d2e25095db538df7c8c40bd3d8116eb765a5384059eb89e6e8d94e2f",
    "rivals.json": "05c96e52a974f904d19d23089d01c2a256616b335a24525bab33867d616f6ff7",
    "sharpened.json": "af6c69b5f1f56d30e67ae53ae832ee5801616261110d8618a6226dbe98e278a3",
    "supplement.json": "1d357b2a8a9664c8842d80839f9607f0994d0ffaa5d043b145f894bff33ad6de",
    "step-score.json": "abcebca40b1dae91d212f7f640c6276a6fd98ce49745aac5692b4bd2a1443707",
}
INPUTS = {
    "Unite_COSMO_HD.txt": "97b0430cd37d5c417d33b40f02f4b5ef3d7f2ef926d500b2c373e527916962b8",
    "Unite_COSMO_covtot_inv_000.npz": "26f60bf49e932f35ae3f2a5ff4ae81088b0d4bb1123178040eba2ea1f886c1c1",
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def regular(p, limit=1 << 20):
    require(
        p.is_file() and not p.is_symlink() and p.stat().st_size <= limit,
        "missing or oversized input",
    )
    with p.open("rb") as f:
        b = f.read(limit + 1)
    expected = PINS.get(p.name, INPUTS.get(p.name))
    require(expected and len(b) <= limit and sha(b) == expected, "unrecognized input")
    return b


def pack(data):
    return (json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
