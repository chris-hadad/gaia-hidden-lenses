"""Use the existing authenticated survey readers with their original module names."""

from pathlib import Path
import importlib
import sys

ROOT = Path(__file__).resolve().parents[1]


def bind(name, folder):
    module = importlib.import_module(name)
    if Path(module.__file__).resolve() != ROOT / folder / (name + ".py"):
        raise ValueError("start in a fresh process to load " + name)
    return module


sys.path[1:1] = [str(ROOT / "surveys"), str(ROOT / "angle")]
bind("common", "surveys")
bind("reference", "surveys")
for item in ("analytic", "measure"):
    bind(item, "")
for item in ("algebra", "equality", "readers"):
    bind(item, "surveys")
bind("survey", "angle")
loader = bind("loading", "surveys")
