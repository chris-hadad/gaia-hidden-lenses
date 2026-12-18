"""Reconstruct the angle explorer from the synthetic proposals. No survey files."""

import json
import math
import numpy as np
import itertools
import sys
from pathlib import Path
from common import require
from decision import BRACKETS
from early import L, BEND, STAR, TARGET_B, UNIT, covariance
from profiles import Curve, MAG, turn
from trial import grid
from horizons import rulers, piece
from upper import record
from bounded import CASES, extent, blend


def examples():
    data = record("refined")
    curve = Curve([2.4], grid(), 16)
    _, a, v = covariance()
    sd = v**0.5
    ref = piece(BEND, STAR, 0.3, 0.5)
    result = {}
    for law, metric, cap, w, _ in CASES:
        name = law + "-" + metric
        rows = []
        for fraction in (0.0, w):
            pair = blend(data[name + "-none"], data[name + "-local"], fraction)
            target = dict(m=0.3, b=TARGET_B)
            center = (
                100
                * rulers(law, 0.3, TARGET_B, 0.5)[1]
                / UNIT
                / (curve.t[-1] + piece(L, BEND, 0.3, 0.5) + ref)
            )
            states = []
            for row in (target, pair["up"], pair["down"]):
                m, b = row["m"], row["b"]
                if "levels" in row:
                    p = row["levels"][-1]
                    log = curve.evaluate(np.asarray(row["levels"]), m)[1][0]
                    length = curve.t[-1] * math.exp(log / MAG)
                else:
                    p = turn(L)
                    length = curve.t[-1]
                numerator = 100 * rulers(law, m, b, 0.5)[1] / UNIT
                baseline = length + piece(BEND, STAR, m, 0.5)
                shift = center + a @ [0.49 * (m - 0.3), b - TARGET_B]
                states.append([float(t) for t in (m, p, numerator, baseline, shift)])
            rows.append(states)
        result[name] = dict(power=BRACKETS[name], cap=cap, amount=w, fields=rows)
    return dict(sd=float(sd), models=result)


def interval_rows(states, sd, k):
    result = []
    for m, p, numerator, baseline, shift in states:
        lo, hi = extent(m, p, k)
        result.append(
            [float((numerator / (baseline + j) - shift) / sd) for j in (hi, lo)]
        )
    return result


def check(data):
    raw = (Path(__file__).resolve().parents[2] / "angle.html").read_text()
    actual = json.loads(raw.split("const example = ")[1].split(";\n")[0])
    require(data["models"].keys() == actual["models"].keys(), "model order")
    require(abs(data["sd"] - actual["sd"]) < 1e-15, "angular unit")
    out = []
    for k, v in data["models"].items():
        old = actual["models"][k]
        for key in ("power", "cap", "amount"):
            require(json.dumps(v[key]) == json.dumps(old[key]), "display parameter")
        for index, states in enumerate(v["fields"]):
            for x, y in zip(
                itertools.chain(*states),
                itertools.chain(*old["fields"][index]),
                strict=True,
            ):
                require(abs(x - y) < 1e-11, "profile parameters")
            for i in range(40, 121):
                out.append([k, index, i, interval_rows(states, data["sd"], i / 20)])
    return out


if __name__ == "__main__":
    data = examples()
    if len(sys.argv) == 2 and sys.argv[1] == "--values":
        print(json.dumps(check(data)))
    else:
        print(json.dumps(data, allow_nan=False, separators=(",", ":")))
