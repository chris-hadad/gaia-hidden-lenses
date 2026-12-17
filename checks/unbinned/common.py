"""Local-only input and proposal checks."""

from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parents[2] / "proposals" / "unbinned"
PINS = {
    "histories.json": "e309c9f3d05282e8717c1f3f4d4816fce90211cd782666786b343190a1800a1e",
    "step-score.json": "abcebca40b1dae91d212f7f640c6276a6fd98ce49745aac5692b4bd2a1443707",
    "score-proposals.json": "2f8f7cd6a24f7ad0014fa9bcba061f92088dbd318e4a9aafa40fdfe51d6ea223",
    "dual.json": "3d71b1e6a241362eb15fec952f56f3d7a99c497fc5995ecb185641abe19f206e",
    "price.json": "8d5554f7a85e7daba703220fe46f3c91dc61a4067593347d0e3d6ed1325e0009",
    "refined.json": "b4380ef5ecc48e5c8e8dee1a4529f78abc5529ebf6e2c7c5d6477714d21c8f91",
    "polished.json": "8dd6b6090453af5faa36d059ece134c31ca2a3608b230ab7b4a5a5508235da03",
    "calculator.json": "9a1d006798b7fd767859667a935b69a337c139d0ab345ddf3b331dcc4aa96026",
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
