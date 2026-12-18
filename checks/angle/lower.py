"""Test a complete list of supporting inequalities and the target power."""

import numpy as np

from common import require
from rules import build, try_rule, standardize
from algebra import covariance
from boundary import challenge
from upper import record
import rising
import falling


def setup(sky):
    c = covariance(sky.p)
    table = falling.table(sky)
    return sky, c, table


def check(case, spec, workspace, auditor=None):
    sky, c, tab = workspace
    law = case["law"]
    up = rising.upper(sky, case, **spec["rising"])
    down = falling.bounds(sky, law, spec["falling"], c, tab)
    args, terms = build(sky, c, case, up, down)
    info = try_rule(args, spec["tilt"])
    cert = dict(rule=info)
    check, base, facets = challenge(args, cert)
    ev = np.linalg.eigvalsh(standardize(args[0]))
    require(ev.min() > 0.2 and ev.max() < 2.2, "small covariance")
    cert.update(
        direct=check,
        rise=up["meta"],
        fall=dict(
            active=down["activity"],
            variation=down["variation"],
            slopes=[min(down["r"]), max(down["r"])],
        ),
        covariance=args[0].tolist(),
        eigen=[min(ev), max(ev)],
    )
    if auditor:
        cert["audit"] = auditor(workspace, case, info, args, terms, base, facets)
    return cert


def run(sky, keys=None, auditor=None):
    proposals = record("refined")
    plans = record("choices")
    require(set(proposals) == set(plans), "scope")
    workspace = setup(sky)
    out = {}
    for name in keys or sorted(proposals):
        ans = check(proposals[name], plans[name], workspace, auditor)
        out[name] = ans
    return out
