"""Test the physical implications separately from the boundary probabilities and simulations."""

import json
import numpy as np
from common import HERE, regular, require
from certificates import replay
from comparison import inputs, values
from profiles import Curve
from trial import grid
from boundary import challenge
from accuracy import layers_check, rays, moments, check_actions, arithmetic


def populations(z, seed, n=1200):
    # Deliberately separate mesh from witness optimization, with a point atom at every acoustic sample.
    t = Curve(
        z,
        np.unique(
            np.r_[
                np.arange(1, 81) / 40,
                0.0233,
                0.1,
                0.15,
                0.20,
                0.64,
                0.685,
                0.805,
                0.915,
            ]
        ),
    )
    rng = np.random.default_rng(seed)
    result = []
    for i in range(n):
        m = rng.choice([0.28, 0.30, 0.31, rng.uniform(0.28, 0.31)])
        mode = i % 6
        if mode == 0:
            q = np.full(
                t.n,
                rng.choice(
                    [
                        1e-12,
                        0.2,
                        0.4,
                        0.55,
                        0.73,
                        0.755,
                        0.80,
                        1.1,
                        1.31,
                        5.0,
                        100.0,
                        1e7,
                    ]
                ),
            )
        elif mode == 1:
            q = np.exp(np.sort(rng.uniform(-15.0, 12.0, t.n)))
        elif mode == 2:
            q = np.sort(0.70 + rng.random(t.n) * 0.1)
        elif mode == 3:
            start = rng.uniform(0.65, 0.85)
            q = np.where(
                np.arange(t.n) < rng.integers(t.n), start, start + rng.uniform(0, 2)
            )
        elif mode == 4:
            q = np.sort(rng.lognormal(-0.3, 0.16, len(t.centers)))
        else:
            q = np.sort(0.75 + rng.uniform(-0.001, 0.001, t.n))
        for a in (q, q[::-1]):
            ac, d, _ = t.evaluate(a, m)
            result.append((ac, d, m - 0.30))
    return [np.array(v) for v in zip(*result, strict=True)]


def limits(args, rise):
    return (
        np.array(
            [args[-1]["low"], args[-1]["high"], rise[-1]["early"], rise[-1]["upper"]]
        )
        - 0.0001
    )


def physical(signals, args, guard):
    C, up, down, _, bias, _ = args
    trials = []
    for j, (Y, T) in enumerate([up, down]):
        v = signals[j::2].copy()
        if j:
            v[:, 4] += bias
        margin = (v[:, :5] @ Y.T - T) / np.sqrt(np.sum((Y @ C) * Y, axis=1))
        if j:
            outer = np.minimum(
                v[:, 3] / np.sqrt(C[3, 3]) + guard[0],
                v[:, 4] / np.sqrt(C[4, 4]) + guard[1],
            )
        else:
            outer = np.minimum(guard[2] - v[:, 5], v[:, 6] + guard[3])
        worst = float(np.max(np.minimum(outer, np.min(margin, axis=1))))
        require(worst < 1.0e-7, "uncovered synthetic null")
        trials.append(dict(n=len(v), outer=int(sum(outer <= 0)), largest=worst))
    return trials


def gaussian(rays, guard, base, facets, args, tilt, seed, means, n=65536):
    ac, mag, m, C = rays
    rng = np.random.default_rng(seed)
    a, b, p, q = base
    t, d = tilt[2:] if len(tilt) == 4 else (1.0, 0.0)
    R = np.linalg.cholesky(C)
    totals = []
    for x, y, h, bias in means:
        mu = ac @ x + mag @ y + m * h
        mu[4] += bias
        num = 0
        for start in range(0, n, 2048):
            draws = rng.standard_normal((min(n - start, 2048), 7)) @ R.T + mu
            z = draws[:, :5]
            X, Y = z @ a - p, z @ b - q
            test = (X > 0) & (Y > 0) & (X + t * Y > d)
            test &= draws[:, 3] / np.sqrt(C[3, 3]) > 1.644854 - guard[0]
            test &= draws[:, 4] / np.sqrt(C[4, 4]) > 1.644854 - guard[1]
            test &= draws[:, 5] / np.sqrt(C[5, 5]) < guard[2] - 1.644854
            test &= draws[:, 6] / np.sqrt(C[6, 6]) > 1.644854 - guard[3]
            use = z[test]
            for rows, c, partner, threshold, w, _, T, D in facets:
                needed = np.maximum(0.0, D - T * (use @ partner - threshold))
                use = use[np.all(use @ rows.T > c + needed[:, None], axis=1)]
            num += len(use)
        totals.append(num)
    return dict(n=n, success=totals, seed=seed)


def check():
    raw = inputs()
    policies = json.loads(regular(HERE / "choices.json"))
    z = np.array(raw[2], float)
    signals = populations(z, 2026121720)
    history = json.loads(regular(HERE / "polished.json"))["all"]["pair"]
    t = Curve(z, grid())
    selected = [(np.zeros(13), np.zeros(len(z)), 0.0)]
    for k in ("up", "down"):
        q, m, b = values(history[k])
        ac, sn, _ = t.evaluate(q, m)
        selected.append((ac, sn, m - 0.30))
    tests = {}
    checks = {}
    collect = {}
    targets = ["free", "pair-0.072", "other-0.072", "bias-0.0107", "weighted-0.074"]

    def consumer(name, label, raw, data, mask, up, rise, ref, spec, row, args, s):
        if name not in checks:
            checks[name] = dict(
                layers=layers_check(data[2], up, rise), fall_error=arithmetic(ref)
            )
            collect[name] = []
        projection, detail = rays(data, mask, rise, ref, spec, s, row, args)
        ac, mag, m, C = projection
        for k in (1, 4, 5):
            v = np.zeros(len(z))
            v[mask] = mag[k]
            collect[name].append(v)
        prob, base, facets = challenge(args, row)
        prediction = (
            signals[0] @ ac.T + signals[1][:, mask] @ mag.T + np.outer(signals[2], m)
        )
        prediction[:, 5:] /= np.sqrt(C.diagonal()[5:])
        guard = limits(args, rise)
        stress = physical(prediction, args, guard)
        rec = dict(arithmetic=detail, cuts=prob, physical=stress)
        if name == "all" and label in targets:
            means = [(*r, (args[4] if j else 0.0)) for j, r in enumerate(selected)]
            if args[4]:
                means.append((*selected[0], args[4]))
            result = gaussian(
                projection,
                guard,
                base,
                facets,
                args,
                spec["tilt"],
                2026121721 + targets.index(label),
                means,
            )
            freq = np.array(result["success"]) / result["n"]
            require(
                min(freq[::3]) > row["rule"]["lower"] - 0.012
                and max(freq[1:3]) < 0.058,
                "Gaussian test",
            )
            rec["draws"] = result
        tests[name + "-" + label] = rec

    actual = replay(raw, policies, consumer)
    actions = check_actions(raw[4], raw[5], collect)
    bounds = {str(n): moments(n) for n in (8, 12, 16, 18)}
    require(max(bounds.values()) < 1e-14, "moments")
    return actual, dict(actions=actions, checks=checks, rows=tests, moments=bounds)
