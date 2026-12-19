"""Check the original prediction before diagnostics. Use the complete covariance for every decision."""

from algebra import covariance
from common import require
from survey import validate_inputs
import comparison
import diagnostic
import hull
import minimum
import model
import obstruction
import predict
import price
import scope_checks
import specific
import tolerance
import verdict


def complete(data, definitions, proposals, check):
    keys, groups, z, _, p = data
    answers = {}

    def accept(name, value):
        answers[name] = value
        check(name, value)

    held = predict.run(data)
    accept("prediction", held)
    accept("geometry", validate_inputs(data))
    c = covariance(p)
    r = held["rank"]
    m, x, d, pfit, cfit = model.both(c, p, keys, r)
    m.update(
        false_partitions=model.misgroup(c, keys, z, r),
        perturbations=predict.stress(p, c, keys, r),
    )
    accept("matrices", m)
    accept("obstruction", obstruction.run(data, c))
    mod, prior = definitions()
    v = comparison.run(data, mod, prior, c, x, d, pfit, cfit, m["exact"])
    accept("power", v)
    del pfit, cfit, x, d
    # The second construction recalculates both tests in memory. No individual
    # signal, identifier, fitted factor or sample incidence is ever serialized.
    old, setups, adverse = comparison.original(data, mod, prior, c)
    require(
        all(old[k]["baseline"] == v[k]["baseline"] for k in comparison.SCOPES),
        "unchanged rules",
    )
    accept("tolerance", tolerance.run(mod, setups, v))
    accept("specific", specific.run(data, c, mod, v, adverse))
    accept("arithmetic", scope_checks.arithmetic(data, mod, prior, proposals, setups))
    accept("price", price.price(data, c, mod, prior, setups, proposals))
    answer = hull.run(data, mod, prior, setups, proposals)
    accept("hull", answer)
    accept("diagnostic", diagnostic.run(data, c, mod, setups, proposals, answer))
    accept("minimum", minimum.solve(c, keys, setups[0][2][:, 1], p))
    return verdict.check(answers), answers
