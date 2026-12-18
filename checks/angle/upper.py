"""Verify the original pairs, both refits, noise controls and milder extensions."""

import json
import numpy as np
from common import HERE, regular, require
from independent import CrossCheck, check_shape
from likelihood import certified, objective
from prediction import previous
import bounded
import pressure


def record(k):
    return json.loads(regular(HERE / (k + ".json")))


def run(sky):
    cross = CrossCheck(sky)
    old = previous()
    out = dict(
        coordinates=pressure.coordinate_check(sky),
        rulers=pressure.horizon_check(sky),
        baseline={},
        extension={},
        refits={},
        continued={},
        cross={},
        prices={},
    )
    for metric in ("release", "paper"):
        for law in ("fixed", "scaled", "integrated"):
            initial = old[
                ("all" if metric == "release" else "paper")
                if law == "fixed"
                else "shared-" + metric
            ]
            key = law + "-" + metric
            pair = {
                k: dict(r, v=r["levels"][-1], e=r["levels"][-1])
                for k, r in initial["pair"].items()
            }
            full, errors = cross.complete(pair, law, metric, "none")
            w = initial["joint"]["weights"]
            out["baseline"][key] = dict(
                errors=errors, gram=full.tolist(), upper=certified(full, w)
            )
            if law != "integrated":
                require(
                    abs(full - initial["G"]).max() < 1e-8
                    and abs(objective(full, w) - initial["joint"]["raw"]) < 1e-8,
                    "inherited law",
                )
            if law != "fixed":
                out["extension"][key] = pressure.matching_old(sky, initial, law)
    keys = {
        law + "-" + metric + "-" + scope
        for law in ("scaled", "integrated")
        for metric in ("release", "paper")
        for scope in ("none", "local", "global", "global-last")
    }
    for file in ("search", "refined"):
        rows = record(file)
        require(rows.keys() == keys, "refit roster")
        wave = {}
        for name, case in rows.items():
            law, met, scope = (case[k] for k in ("law", "metric", "scope"))
            tv = case["tv"]
            require(
                name
                == law + "-" + met + "-" + scope + ("-last" if tv is not None else ""),
                "specification",
            )
            raw, errors = cross.complete(case["pair"], law, met, scope, tv)
            lam = case["joint"]["weights"]
            require(
                np.max(abs(case["G"] - raw)) < 1e-8
                and abs(objective(raw, lam) - case["joint"]["estimate"]) < 1e-8,
                "refit proposal",
            )
            ceiling = certified(raw, lam)
            result = sky.report(case["pair"], law, met, scope, (tv, tv))
            require(
                np.max(abs(np.array(result["innovation"]) - case["innovation"])) < 1e-8,
                "angular residuals",
            )
            wave[name] = dict(errors=errors, upper=ceiling, **result)
            if file == "refined":
                if scope == "none":
                    # The same dismissal must survive a *globally* ordered continuation.
                    # In the integrated law recompute r_d even without an angle observation.
                    altered = {
                        k: dict(r, v=r["levels"][-1], e=r["levels"][-1])
                        for k, r in case["pair"].items()
                    }
                    for sign, t in altered.items():
                        check_shape(t, sign, "global")
                    complete, err = cross.complete(altered, law, met, "none")
                    out["continued"][name] = dict(
                        gram=complete.tolist(),
                        errors=err,
                        upper=certified(complete, lam),
                    )
                if scope == "local":
                    out["cross"][name] = pressure.cross(sky, case)
                if ceiling["dual"] < 0.8:
                    out["prices"][name] = pressure.price(sky, case, raw, ceiling)
        out["refits"][file] = wave
    out["slope"] = bounded.audit(sky, cross, record("refined"))
    return out
