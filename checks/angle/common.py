"""Shared survey readers and authenticated angle proposals."""

from pathlib import Path
import hashlib
import json
import sys

CHECKS = Path(__file__).resolve().parents[1]
HERE = CHECKS.parent / "proposals/angle"
# Reuse the earlier readers. Keep the current calculation first in the module search.
sys.path.insert(1, str(CHECKS / "surveys"))
PINS = {
    "refined.json": "e9c47e9deedeb9b1f7c2ba47da5a1d88b5f6f54da880e08b0474bd1380f5d13f",
    "search.json": "0bc89e2f58284c3086f8bdfb8d9c3442a0ef21d8bfaaa062f4d5832e71828562",
    "choices.json": "3929a8cc0fb5e227b23e16f51c8a295a24121696ff6330a057ca7b8c5373e65e",
    "polished.json": "4582cbb0c7ddfbfe2afea0c90a0300629f727e9f44cb3550315500abb50ba2ff",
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
