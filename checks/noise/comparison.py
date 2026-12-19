"""Value of one hypothetical measurement. Reuse the two fixed tests without optimizing them."""

import numpy as np
from common import require
from model import sym, infinity, local_inverse, shape
from certificate import contrast_bound, response, feasible, joint_check

SCOPES = ("scaled-release-none", "scaled-release-local")
STRENGTHS = (0.0, 0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.25, 0.40, 0.60, 0.80, 1.0)


def covariance_allowance(original, remaining):
    """Transport per-entry error from old SDs to the reduced Gaussian law."""
    require(
        original.shape == remaining.shape == (5, 5)
        and min(original.diagonal()) > 0
        and min(remaining.diagonal()) > 0,
        "variance cancellation",
    )
    s = np.sqrt(remaining.diagonal())
    scaled = remaining / np.outer(s, s)
    eigen = np.linalg.eigvalsh(sym(scaled))
    require(eigen[0] > 0.26 and eigen[-1] < 2.2, "calibrated covariance")
    ratios = original.diagonal() / remaining.diagonal()
    # Absolute error in each entry <= 1e-7 times its two original SDs.
    relative = 1.0001e-7 * sum(ratios) / (eigen[0] - 1e-6)
    require(relative < 0.01, "unstable subtraction")
    tv = np.sqrt(5 / 8) * relative / np.sqrt(1 - relative)
    require(tv < 4.0e-6 and 0.9999 * (0.05 + tv) < 0.05, "thinning reserve")
    return dict(
        max_ratio=float(max(ratios)),
        relative=float(relative),
        tv=float(tv),
        min_eigen=float(eigen[0]),
    )


def orientation_room(exact):
    floor = min(exact["modular_lower"], exact["second_lower"])
    return 8 <= floor <= exact["dimension"]


def classify(mod, args, tilt, cross, strength):
    """Only the main rule uses the innovation. The six original guards stay as they were."""
    require(0 <= strength <= 1 and cross.shape == (2,), "calibration")
    w = np.zeros(5)
    w[[0, 4]] = cross
    c = args[0] - strength * np.outer(w, w)
    arithmetic = covariance_allowance(args[0], c)
    adjusted = (c, *args[1:])
    trial = mod["rules"].try_rule(adjusted, tilt)
    checked, _, _ = mod["boundary"].challenge(adjusted, dict(rule=trial))
    rows = checked["checks"]
    require(
        [r["count"] for r in rows] == [600, 780]
        and min(r["alpha"][0] for r in rows) > 0.019
        and max(max(r["max_abs_r"], r["max_corner_corr"]) for r in rows) < 0.82,
        "probability allowance",
    )
    return dict(
        lower=trial["lower"],
        base=trial["base"],
        loss=float(np.sum(trial["lost"])),
        guards=trial["cost"],
        arithmetic=arithmetic,
        checks=rows,
    )


def original(data, mod, records, c):
    sky = mod["prediction"].Sky(data)
    second = mod["independent"].CrossCheck(sky)
    tab = mod["falling"].table(sky)
    work = sky, c, tab
    out = {"checks": mod["accuracy"].constants(work)}
    setups = []
    adverse = []
    for name in SCOPES:
        case = records["refined"][name]
        spec = records["choices"][name]
        law, metric, scope = (case[k] for k in ("law", "metric", "scope"))
        require(
            (law, metric, scope) == tuple(name.split("-")) and case["tv"] is None,
            "one target",
        )
        pair = case["pair"]
        g, err = second.complete(pair, law, metric, scope)
        result = sky.report(pair, law, metric, scope)
        require(
            np.max(abs(g - case["G"])) < 1e-8 and np.max(abs(g - result["G"])) < 1e-8,
            "rival check",
        )
        # Keep both rivals at their original offsets, tied to the same target.
        completed = sky.assemble(pair, law, metric, scope)[5]
        adverse.append(sky.p @ completed)
        lam = case["joint"]["weights"]
        upper = mod["likelihood"].certified(g, lam)
        require(
            abs(upper["dual"] - records["upper"][name]["upper"]["dual"]) < 1e-9,
            "original ceiling",
        )
        up = mod["rising"].upper(sky, case, **spec["rising"])
        down = mod["falling"].bounds(sky, law, spec["falling"], c, tab)
        args, terms = mod["rules"].build(sky, c, case, up, down)
        check = mod["accuracy"].check_scores(work, case, args, terms)
        require(
            np.max(abs(args[0] - records["lower"][name]["covariance"])) < 1e-8
            and args[4] == 0,
            "unchanged measurement",
        )
        base = classify(mod, args, spec["tilt"], np.zeros(2), 0.0)
        require(
            abs(base["lower"] - records["lower"][name]["rule"]["lower"]) < 1e-9,
            "original rule",
        )
        prices = {}
        for k in (0.05, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30):
            v = mod["likelihood"].certified(g + k * k * np.eye(2), lam)
            prices[str(k)] = v["dual"]
        out[name] = dict(
            baseline=base,
            ceiling=upper,
            weak_overlap=prices,
            checks=check,
            inverse_check=err,
            gram=g.tolist(),
            brightness=result["parts"][1],
        )
        setups.append((args, spec["tilt"], terms[1][[0, 4]].T))
    return out, setups, np.hstack(adverse)


def check_model_action(c, p, d, x, pfit, cfit, w, q):
    out = {}
    v = sym(w.T @ c @ w)
    fitted = sym((w.T @ x) @ (w.T @ x).T)
    within = w.T @ d @ w
    out.update(
        original=v.tolist(),
        coherent=fitted.tolist(),
        local=within.tolist(),
        fraction=(fitted.diagonal() / v.diagonal()).tolist(),
        sum_error=float(abs(v - fitted - within).max()),
    )
    if cfit is not None:
        out["reverse_action"] = float(abs(w.T @ (cfit - c) @ w).max())
    # The profiled adversarial differences use the same original offset solution.
    shifts = c @ q
    if pfit is not None:
        out["forward_action"] = float(abs(shifts.T @ (pfit - p) @ shifts).max())
    out["profile_check"] = float(abs(p @ shifts - q).max())
    return out


def adverse_control(c, p, d, w, q, coef, strength):
    """A different measurement of the same strength on the same decomposition."""
    from scipy.linalg import cholesky

    x = cholesky(c - d, lower=True)
    z = np.column_stack([w, q])
    rng = np.random.default_rng(618)
    v = rng.normal(size=len(c))
    span = np.linalg.qr(x.T @ z, mode="reduced")[0]
    v -= span @ (span.T @ v)
    v /= np.linalg.norm(v)
    a = np.sqrt(strength) * x @ v
    # Explicit augmented precision and both matched likelihood distances.
    den = 1 - a @ p @ a
    require(den > 0, "innovation")
    delta = c @ q
    gram = delta.T @ p @ delta
    b = p @ a
    extra = delta.T @ (p + np.outer(b, b) / den) @ delta
    adverse_error = float(np.max(abs(extra - gram)))
    require(max(adverse_error, np.max(abs(z.T @ a))) < 1e-7, "orthogonal measurement")
    return dict(
        inactive_error=adverse_error,
        unused_variance=float(den),
        active=joint_check(c, d, w, strength, coef),
    )


def run(data, mod, records, c, x, d, pfit, cfit, exact):
    keys, _, _, _, p = data
    out, settings, matched = original(data, mod, records, c)
    up, v = settings[0][2].T
    other, v2 = settings[1][2].T
    require(np.array_equal(v, v2), "common contrast")
    # Improve conditioning before making a joint certificate.
    w = np.column_stack([up, v, other - up])
    info, b, sd = contrast_bound(c, p, keys, w, x)
    out["joint"] = info
    out["action"] = check_model_action(c, p, d, x, pfit, cfit, w, matched)
    out["certified_rank_floor"] = min(exact["modular_lower"], exact["second_lower"])
    if not orientation_room(exact):
        out["status"] = "insufficient certified dimension"
        return out
    if info["min_eigen"] <= 1e-6:
        # The one-contrast bounds remain meaningful even if no joint certificate works.
        out["status"] = "unresolved joint orientation"
        return out
    coef = response(b, 0.0)
    require(feasible(b, coef), "decimal slack")
    cross = sd * coef
    out.update(
        status="common orientation",
        standardized=coef.tolist(),
        response=cross.tolist(),
        least_slack=float(np.linalg.eigvalsh(b - np.outer(coef, coef))[0]),
    )
    # Keep a true positive block remainder on the full unrounded experiment.
    # This construction is illustrative. The universal result uses the dual.
    slack = infinity(c - d - x @ x.T) + 1e-6
    _, lo = local_inverse(d, shape(keys))
    if lo > slack:
        candidate = d - slack * np.eye(len(c))
        kind = "fitted with slack"
    else:
        candidate = 0.0004 * np.eye(len(c))
        kind = "uniform floor"
    out["rotation"] = dict(
        kind=kind,
        allowance=slack,
        **adverse_control(c, p, candidate, w, matched, cross, 0.6),
    )
    for j, (name, (args, tilt, weights)) in enumerate(
        zip(SCOPES, settings, strict=True)
    ):
        a = cross[:2].copy()
        a[0] += j * cross[2]
        series = {}
        for t in STRENGTHS[1:]:
            try:
                series[str(t)] = classify(mod, args, tilt, a, t)
            except ValueError as exc:
                # An out-of-range fixed rule cannot certify this cell.
                series[str(t)] = dict(held=str(exc))
        out[name]["calibrated"] = series
    return out
