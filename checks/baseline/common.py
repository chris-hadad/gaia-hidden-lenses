"""Read only the four distributed comparison files."""

from pathlib import Path
import hashlib
import json

PINS = {
    "evidence": "af02471b61360ede09ec470d6d3af515b429ce74b545f5f23abf84eff73d34f2",
    "prices": "e212fecf077a46080730b98c323dcdcca8ed9645525357f18192a1b6a0452a0d",
    "rules": "c380a2f88ac79636fd06077846af06e91672b4fd6f455d39211db4b519e1ae06",
    "settings": "f0cbd9ba3dda8cb80908a1ae9f2383b547801c87f26a8c210554c6f34622fe98",
}


def require(x, message):
    if not x:
        raise ValueError(message)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def pack(o):
    return (json.dumps(o, indent=2, allow_nan=False, sort_keys=True) + "\n").encode()


def load(k):
    pin = PINS[k]
    b = Path(__file__).with_name(k + ".json").read_bytes()
    require(sha(b) == pin, "Changed " + k)
    return json.loads(b)


def lookups(k):
    import numpy as np

    return {n: np.array(x) for n, x in load("rules")["scores"][k].items()}
