"""Recheck the experiment on the fixed input projection. No search or observed mean fit."""

import json

import accuracy
from common import pack, require
import confirm
import decision
import distance_price
import loading
import lower
from prediction import Sky
import simulation
import stress
from survey import validate_inputs
import upper


def full():
    out = {}

    def accept(label, data):
        out[label] = json.loads(pack(data))

    projection = loading.load()
    accept("survey", validate_inputs(projection))
    accept("simulation", simulation.verify())
    sky = Sky(projection)
    accept("upper", upper.run(sky))
    ws = lower.setup(sky)
    a = accuracy.constants(ws)
    checker = stress.Checker()
    bands = dict(
        adverse=distance_price.upper(sky, upper.record("refined")), protected={}
    )

    def with_price(ws, row, rule, args, terms, base, facets, sharp=False):
        key = row["law"] + "-" + row["metric"]
        if (
            row["scope"] == "local"
            and key in distance_price.FAILURES
            and sharp == (key == "scaled-paper")
        ):
            radius = 0.20 if sharp else 2.0
            v = distance_price.lower(
                sky,
                row["law"],
                -terms[2][0, 2],
                radius,
                args,
                base,
                facets,
                rule,
                sharp,
            )
            require(v["lower"] > (0.80001 if sharp else 0.8004), "positive band")
            bands["protected"][key] = v

    def ordinary(ws, row, rule, args, terms, base, facets):
        with_price(ws, row, rule, args, terms, base, facets)
        return checker.standard(ws, row, rule, args, terms, base, facets)

    def revised(ws, row, rule, meta, args, terms, base, facets):
        with_price(ws, row, rule, args, terms, base, facets, True)
        return checker.sharp(ws, row, rule, meta, args, terms, base, facets)

    results = lower.run(sky, auditor=ordinary)
    trials = {k: v.pop("audit") for k, v in results.items()}
    accept("lower", results)
    k = decision.CLOSE
    narrow = confirm.run(
        ws, upper.record("refined")[k], upper.record("choices")[k], True, revised
    )
    trials["tightened"] = narrow.pop("audit")
    accept("sharper", narrow)
    accept("exercises", dict(constants=a, cases=trials))
    require(
        bands["adverse"].keys()
        == bands["protected"].keys()
        == {"scaled-paper", "integrated-release"},
        "distance prices",
    )
    accept("bands", bands)
    summary = decision.certify(out)
    return summary, out
