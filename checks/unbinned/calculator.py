"""Three sufficient numbers for each view of one fixed pair. No sample export."""

import json
import numpy as np
from common import HERE, regular, require
from audit3 import load_data
from profiles import Curve, Law, Case, objective
from profiles import values
from trial import grid


def numbers():
    _, z, _, p = load_data()
    h = json.loads(regular(HERE / "histories.json"))
    out = {}
    t = Curve(z, grid())
    for sign in ["down", "up"]:
        proposal = h["all-free"][sign]["full"]
        args = values(proposal)
        record = {}
        for form in ["full", "spline", "plus"]:
            law = Law(p, z, form)
            v = objective(law, Case(), t)(*args)[0]
            y, _, _, k = objective(law, Case(step=1), t)(*args)
            delta = k["delta"]
            require(abs(y + law.info * delta**2 - v) < 1e-8, "quadratic")
            record[form] = dict(
                base2=float(v), information=float(law.info), shift=float(delta)
            )
            for e in [0, 0.004, 0.01, 0.025, 0.03]:
                zeta = np.clip(delta, -2 * e, 2 * e)
                check = v + law.info * zeta * (zeta - 2 * delta)
                target = objective(law, Case(step=e), t)(*args)[0]
                require(abs(check - target) < 1e-8, "quadratic replay")
        out[sign] = record
    return out
