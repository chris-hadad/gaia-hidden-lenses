"""Resolve the existing survey reader and angle definitions in a fresh process."""

from pathlib import Path
import importlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
PROPOSALS = ROOT.parent / "proposals/noise"
PINS = {
    "redshift.json": "7e6fada0e3306f042752aae92b351852a245b6fd97ee153f0e1285ff041af0fc",
    "reference.json": "b18550d97f9cd1f578aa8c0aa092d795baef19c4327174ca25c8c382a9b12bb9",
}


def bind(name, folder):
    mod = importlib.import_module(name)
    if Path(mod.__file__).resolve() != ROOT / folder / (name + ".py"):
        raise ValueError("ambiguous definition " + name)
    return mod


sys.path.insert(1, str(ROOT / "angle"))
common = bind("common", "angle")
bind("reference", "surveys")
# reference also shares the earliest numerical definitions.
sys.path[1:1] = [str(ROOT / "angle"), str(ROOT / "surveys")]


def proposal(name):
    path = PROPOSALS / name
    common.require(
        path.is_file() and not path.is_symlink() and path.stat().st_size < 128 << 10,
        "proposal",
    )
    data = path.read_bytes()
    common.require(common.sha(data) == PINS[name], "proposal changed")
    return json.loads(data)


def formulae():
    vals = proposal("reference.json")
    for k in ("refined", "choices"):
        vals[k] = json.loads(common.regular(common.HERE / (k + ".json")))
    defs = {}
    for name in (
        "early horizons prediction layers projection scale rising falling joint corner "
        "rules boundary likelihood independent accuracy"
    ).split():
        defs[name] = bind(name, "angle")
    for name in ("loading", "algebra", "profiles", "trial", "equality", "readers"):
        bind(name, "surveys")
    for name in ("analytic", "measure"):
        bind(name, "")
    return defs, vals
