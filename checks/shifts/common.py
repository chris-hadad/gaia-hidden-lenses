"""Fixed artificial choices and derived summaries. No network or external files."""

from hashlib import sha256
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
EXPECTED = {
    "results": "59a7ab8abdbf9709bdb6b2d98feb70f7dbdf583f9edc1f3763363677460d6343",
    "draw": "1bca819432413d7c2a460845059e01888a59fe20a81cea31419876d1e1d31e0d",
    "failures": "decdbc4532eea7d4eadbbe3667d2e7d812c597b4200bc6f09a02e8ba9c6c1d8b",
    "forecasts": "c7f1384f3712b211c9255bea6263ee6fd8d7e4540d8a7fcd739289781df590de",
    "scores": "b65c8c3e5c9366a698d3833781e7a0d1e2d725cf875092cc42a460aca3e7704a",
    "settings": "6c6580dbb4bc37ea3c61c03765c02fe9f1d17a0ccd7979b84ee85dcdbdddf835",
    "choices": "a0d1d233317cfb80eec7bf62ea5d0b633136ac6c96a11b15fcbd531292eff025",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(b):
    return sha256(b).hexdigest()


def pack(x):
    return json.dumps(x, sort_keys=True, allow_nan=False).encode()


def data(name):
    require(name in EXPECTED, "Unknown study input")
    base = HERE.parent / "companions" if name in ("choices", "results") else HERE
    b = (base / (name + ".json")).read_bytes()
    require(sha(b) == EXPECTED[name], "Changed " + name)
    return json.loads(b)
