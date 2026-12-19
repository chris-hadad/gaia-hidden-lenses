"""Full-law checks for the four illustrative redshift responses, including offset refitting."""

import numpy as np
from common import require
from model import infinity, sym
from comparison import SCOPES, classify
from specific import derivative, second

NAMES = ("linear_hd", "linear_both", "step_hd", "step_both")
# Chosen *after* the comparison to exhibit the narrow windows in these examples.
WINDOW = (0.933, 0.914, 0.94, 0.92)


def precision(p, y, t):
    v = p @ y
    alpha = 1 - t * (y @ v)
    require(0.60 < alpha <= 1.0 and 0 < t <= 1, "response norm")
    return sym(p + t * np.outer(v, v) / alpha)


def price(data, c, mod, prior, settings, proposals):
    keys, groups, z, hel, p = data
    z, h = np.array(z, float), np.array(hel, float)
    sky = mod["prediction"].Sky(data)
    y = derivative(z, h)
    alt = second(z, h, mod)
    require(
        np.max(abs(y - alt)) < 1e-10
        and abs(y).max() < 0.2
        and np.max(abs(sky.x.T @ sky.prof.apply(y)[0])) < 1e-7,
        "shift accuracy",
    )
    report = {}
    require(set(proposals) == set(NAMES), "all response variants")
    for j, (model, t0) in enumerate(zip(NAMES, WINDOW, strict=True)):
        k = y[:, j]
        norm = float(k @ p @ k)
        reduced = float(sky.prof.gram(k))
        item = dict(full=norm, profiled=reduced, levels={})
        require(0 < reduced <= norm < 0.35, "amplitude")
        for t in (0.90, t0, 1.0):
            # Equivalent one-coordinate regression and two different complete inversions.
            pc = precision(p, k, t)
            direct = mod["prediction"].Sky((keys, groups, data[2], data[3], pc))
            cross = mod["independent"].CrossCheck(direct)
            other = c - t * np.outer(alt[:, j], alt[:, j])
            defect = infinity(pc @ other - np.eye(len(pc)))
            require(defect < 1e-7, "augmented inverse")
            row = dict(product=defect)
            for i, (name, (args, tilt, w)) in enumerate(
                zip(SCOPES, settings, strict=True)
            ):
                source = proposals[model] if not i else prior["refined"][name]
                lam = source["weights"] if not i else source["joint"]["weights"]
                pair = source["pair"]
                scope = "local" if i else "none"
                actual, errors = cross.complete(pair, "scaled", "release", scope)
                g, _, _, _, _, d, _, _ = sky.assemble(pair, "scaled", "release", scope)
                # Offset readjustment uses only the component outside the free levels.
                coeff = d.T @ (p @ k)
                g2 = g + t * np.outer(coeff, coeff) / (1 - t * reduced)
                test = direct.assemble(pair, "scaled", "release", scope)
                right = test[5]
                exact = right.T @ (p @ right)
                value = right.T @ (p @ k)
                exact += t * np.outer(value, value) / (1 - t * norm)
                err = max(
                    float(abs(g2 - actual).max()), float(abs(exact - test[1][1]).max())
                )
                require(
                    err < 1e-8
                    and abs(right).max() < 0.20
                    and abs(value).max() < 0.4
                    and np.max(abs(test[4])) < 0.10,
                    "conditional law",
                )
                upper = mod["likelihood"].certified(actual, lam, pad=0.0003)
                b = w.T @ k
                require(
                    max(abs(b)) < 0.5
                    and max(np.sum(abs(w), axis=0)) < 1000
                    and np.min(np.diag(args[0])[[0, 4]]) > 6.0,
                    "monitor covariance",
                )
                lower = classify(mod, args, tilt, b, t)
                require(lower["lower"] <= upper["dual"], "opposite bounds")
                row[scope] = dict(error=err, check=errors, upper=upper, lower=lower)
            item["levels"][str(t)] = row
        report[model] = item
    return report
