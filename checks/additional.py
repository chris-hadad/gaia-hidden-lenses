"""Check known cross-covariance and bounded, signed calibration steps separately."""

from analytic import D, require
from candles import Law
from wedge import test
from mixture import dual


def additional(z, C, proposals, verbose=False):
    scores = proposals["scores"]
    pairs = proposals["pairs"]
    require(len(scores) == 13 and len(pairs) == 6, "stress roster")
    result = {"scores": {}, "pairs": {}}
    for k, rec in scores.items():
        law = Law(z, C, rec["case"])
        if "step" in k:
            require(
                law.bias == "step"
                and law.eps in (D(".004"), D(".010"))
                and not law.rho,
                "step design",
            )
        else:
            require(
                law.bias == "none" and law.rho in (D("-.8"), D(".8"), D(".2")),
                "correlation design",
            )
        proof = test(law, rec["plan"])
        result["scores"][k] = proof
        if law.rho:
            require(D(proof["lower"]) > D(".8"), "known cross-block guarantee")
        if verbose:
            print(k, proof["lower"], flush=True)
    for k, rec in pairs.items():
        law = Law(z, C, rec["case"])
        proof = dual(law, rec["rows"], rec["ls"], rec["n"])
        require(law.rho in (D("-.8"), D(".8"), D("-.2"), D(".2")), "coupling")
        if law.rho == D("-.2"):
            require(D(proof["dual"][1]) < D(".8"), "opposite coupling")
        else:
            require(
                scores[k]["case"] == rec["case"]
                and D(result["scores"][k]["lower"]) <= D(proof["dual"][1]),
                "common design",
            )
        result["pairs"][k] = proof
        if verbose:
            print(k, proof["dual"], flush=True)
    return result
