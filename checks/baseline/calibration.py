"""Recompute one rule against both adversarial populations."""

from .common import require
from .sky import D
from .tails import prepare, trial, sufficient
from .risk import decision
from .validate_tail import check_table, verify_risk

KEYS = [
    "old",
    "new",
    "chord",
    "across",
    "fit",
    "profile",
    "profile4",
    "uncut",
    "clean-new",
    "clean-across",
]
PRECISION = ["fit", "profile", "profile4", "uncut"]
RELEASES = ("long", "short")
CONFIG = D["validation"]
M = CONFIG["blocks"] * CONFIG["block_size"]


def question(k, key, table, scores, n, verify=True):
    ordinary = key.startswith("clean-")
    better = key in PRECISION
    rows = prepare(table, scores, n, k + "/" + key, better, ordinary, CONFIG["tilts"])
    audit = [check_table(tab, scores, r, n) for tab, r in zip(table, rows)]
    for r in rows:
        require(len(r["tilts"]) == 16 and r["width"] > 0, "nonconstant")
    original = [r | dict(M=r["tightening"]["previous"]) if better else r for r in rows]
    base = decision(original, 800, ratio=0.75)
    at = [trial(rows, 800, s) for s in (0.01, 0.001, 0.0001)]
    costs = [sufficient(rows, s) for s in (0.01, 0.001, 0.0001)]
    if not better:
        require(abs(at[0]["power"] - base["power"]) < 1.0e-8, "legacy comparison")
    require(at[0]["power"] >= base["power"] - 1.0e-8, "valid refinement")
    inverse = verify_risk(rows, at + costs) if verify else None
    print(
        k,
        key,
        at[0]["power"],
        base["power"],
        [cost.get("n") for cost in costs],
        flush=True,
    )
    return dict(
        rule=key,
        view=key.removeprefix("clean-"),
        ordinary=ordinary,
        rows=rows,
        at=at,
        costs=costs,
        first=base,
        dual_checks=audit,
        inverse=inverse,
    )
