"""What if only one set of distance measurements can be improved?"""

from analytic import D, require
from candles import Law, precision
from mixture import dual
from wedge import test


def rescale(z, C, case, unit, fraction):
    law = Law(z, C, case)
    d = D(fraction)
    require(
        0 < d < 1
        and d.as_tuple().exponent >= -6
        and law.f == 1
        and law.rho == 0
        and law.h == 13
        and unit in ("candle", "acoustic")
        and law.offset,
        "one block",
    )

    # Here d is an exact finite decimal retained fraction of the original standard deviation.
    def reduced(raw):
        require(
            all(len(x.as_tuple().digits) < 40 for r in raw for x in r),
            "coefficient precision",
        )
        return [[t * d * d for t in r] for r in raw]

    if unit == "candle":
        law.C = reduced(law.C)
        law.pc = precision(tuple(map(tuple, law.C)))
    else:
        law.B = reduced(law.B)
        law.pb = precision(tuple(map(tuple, law.B)))
    law.e = law.inverse(law.u)
    return law


def one_block(z, C, scores, data):
    out = {}
    for key, row in data.items():
        case = row["case"]
        unit, fraction = row["change"]
        law = rescale(z, C, case, unit, fraction)
        if "score" in row:
            record = scores[row["score"]]
            require(case == record["case"], "same calibration")
            result = test(law, record["plan"])
            require(D(result["lower"]) > D(".80"), "one-block score")
        elif "ls" in row:
            result = dual(law, row["rows"], row["ls"])
            require(D(result["dual"][1]) < D(".80"), "one-block upper")
        else:
            result = law.evaluate(row["row"])
            require(D(result["ceiling"]) < D(".80"), "one-block rival")
        out[key] = result
    return out
