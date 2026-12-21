"""Prospective independent transfer checks, in original parent order. All systems artificial."""

from math import sqrt, log, pi
import numpy as np
from scipy.stats import beta
from .original import wide_elements, anomaly, project, inner, split_noise, measure
from .common import load, require, sha, lookups
from .response import Pair, D
from .readback import code, gate
from .fit_check import Instrument, ScanFit
from .profiles import Profile
from .sky import OPTIONS

NAMES = (
    "base",
    "ordinary",
    "fast",
    "slow",
    "complete65",
    "endpoint",
    "outside-grid",
    "aligned",
    "eccentric",
    "larger-J",
    "late",
    "mass3",
    "mass6",
    "uniform",
    "round",
    "high-e",
    "steep",
    "colour",
    "tight",
    "larger-noise",
    "common-trend",
    "weights-plus",
    "weights-minus",
    "clock",
)
RULES = ("profile", "profile4", "fit", "uncut", "clean-new", "clean-across")
GROUP = 800
BLOCK = 32768
REPEATS = 128
DELTA = 2.0e-6


def make_designs():
    weights = {
        w["mission"]: np.array(w["delta"])
        for w in load("evidence")["windows"]["weights"]
    }
    models = {"base": Instrument("long")}
    for term, sgn in (("weights-plus", 1), ("weights-minus", -1)):
        a = ScanFit("early", 1 + sgn * weights["early"])
        b = ScanFit("long", 1 + sgn * weights["long"])
        inst = Instrument("long", old=a, new=b)
        require(
            np.max(abs(inst.S - models["base"].S)) < 1.0e-11, "different covariance"
        )
        models[term] = inst
    return models


def models(scenario, draw, a, e, weights):
    # Evaluate the interpolation probabilities directly before drawing one type.
    coord = 20 * np.log(a / 3800) / log(125000 / 3800)
    b = np.searchsorted([0.45, 0.7, 0.82], e, side="right")
    left = np.minimum(19, np.maximum(0, np.floor(coord).astype(int)))
    rat = (coord - left)[:, None]
    mix = weights[21 * b + left] * (1 - rat) + weights[21 * b + left + 1] * rat
    kind = np.sum(draw[6, :, None] >= np.cumsum(mix, axis=1)[:, :-1], axis=1)
    P, u, J = np.array(OPTIONS)[kind].T
    active = kind > 0
    P = np.where(active, P, 60.0)
    J = np.where(active, J, 0.08)
    fix = {
        "endpoint": (80.0, 0.10, 0.30),
        "outside-grid": (67.0, 0.05, 0.23),
        "larger-J": (60.0, 0.0, 1.10),
        "late": (96.0, 0.0, 0.50),
    }
    if scenario in fix:
        P, u, J = [np.full_like(P, f) for f in fix[scenario]]
        active = draw[6] < 0.18
    if scenario == "eccentric":
        u[:] = 0.45
    if scenario == "ordinary":
        active[:] = False
    return P, u, J, active


def sky_path(u, inst, values, aligned=False, colour=False):
    P, e, J, active = values
    idx = np.flatnonzero(active)
    motion = np.zeros((len(active), len(inst.times)), dtype=np.complex128)
    size = np.zeros(len(active))
    if not len(idx):
        return motion, size
    law = np.where(inst.times < -10, 3, 4) if colour else 4
    x, r = inner(
        u[:, idx], inst.times, P[idx], e[idx], J[idx], active[idx], aligned, law
    )
    motion[idx] = x
    size[idx] = r.max(axis=1)
    return motion, size


def apply_controls(sc, obs, u, size):
    # Supplied to fit on every packet that would be available. All shifts in mas.
    if sc == "common-trend":
        obs = obs.copy()
        shift = 0.050 / (0.15 * 4.74047)
        obs[:, 0] -= 26.25 * shift
        obs[:, [2, 6]] += shift
    if sc == "clock":
        obs = obs.copy()
        obs[:, :2] += obs[:, 2:4] * np.array([0.3330715956859, 0.119697654575])
        obs[:, 4:6] += obs[:, 6:8] * np.array([-0.2064402336985, 0.0751149750524])
    use, clean = gate(obs)
    eligible = obs[use].copy()
    scaled = (
        np.linalg.norm(eligible[:, 6:], axis=1)
        * 0.15
        * np.sqrt(np.linalg.norm(eligible[:, 4:6], axis=1) * 0.15)
        / (2 * pi)
    )
    chance = {
        "fast": np.where(scaled > 0.65, 1.0, 0.6),
        "slow": np.where(scaled > 0.65, 0.6, 1.0),
        "complete65": 0.65,
    }.get(sc, 0.8)
    resolved = size[use] >= (12 if sc == "tight" else 18)
    delivery = (u[11, use] < chance) & ~resolved
    return eligible, use, delivery, clean[use], resolved


def collect(k, side, source, weights, designs, view, check, stage):
    """One chunk of candidate systems. No survivors outside the counted parent."""
    u, params, noise = source
    name = k if k in designs else "base"
    inst = designs[name]
    a, e, M, A, B = params
    d = D["clocks"][side]
    band = {"mass3": 0.03, "mass6": 0.06}.get(k, 0.0)
    d *= sqrt(1 + (1 - 2 * side) * band)
    if d not in stage:
        stage[d] = project(params, inst.times, d)
    close = (
        k
        if k
        in (
            "aligned",
            "colour",
            "eccentric",
            "ordinary",
            "endpoint",
            "outside-grid",
            "larger-J",
            "late",
        )
        else "base"
    )
    if close not in stage:
        values = models(close, u, a, e, weights)
        light, size = sky_path(u, inst, values, close == "aligned", close == "colour")
        stage[close] = (light, size, values[-1])
    light, size, hidden = stage[close]
    mult = 2.0 if k == "larger-noise" else 1.0
    # The scan design changes weights, not dates. Instrument readout is evaluated anew.
    key = (name, d, close, mult)
    if key not in stage:
        stage[key] = measure(inst, stage[d], light, noise, mult)
    y, use, present, clean, resolved = apply_controls(k, stage[key], u, size)
    valid = hidden[use]
    lost = ~clean
    censored = y.copy()
    censored[lost, 6:] = np.nan
    summaries = view.summarize(censored * 0.15)
    keep, labels = view.label(y * 0.15, include_uncut=True)
    require(np.array_equal(clean, keep), "velocity gate")
    if check:
        for omit, q in ((False, "profile"), (True, "profile4")):
            require(
                np.array_equal(code(designs["base"], censored, omit), summaries[q]),
                "labels " + q,
            )
    data = labels | summaries
    cells = np.stack(
        [np.where(present, data[r.removeprefix("clean-")], -1) for r in RULES]
    )
    count = np.array(
        [
            len(a),
            len(y),
            sum(valid),
            sum(present),
            sum(clean & present),
            sum(valid & present),
            sum(valid & present & clean),
            sum(resolved),
            sum(lost),
        ]
    )
    return cells.astype(np.int16), count


def parent(u, shape, size, inst, rng):
    params = wide_elements(u, shape, size)
    a, e, M, A, B = params
    E = anomaly(M, e)
    t = abs(a * ((np.cos(E) - e) * A + np.sqrt(1 - e * e) * np.sin(E) * B))
    broad = (t > 7950) & (t < 12050)
    first = u[:, broad]
    return first, [v[broad] for v in params], split_noise(rng, first.shape[1], inst)


def audit(side, repeat, seed, trace=True):
    controls = load_controls()
    weights = opponent()[side]
    inst = make_designs()
    view = Profile(Pair("long"))
    rng = np.random.default_rng(seed)
    z = {name: [] for name in NAMES}
    counts = {name: np.zeros(9, dtype=np.int64) for name in NAMES}
    for j in range(repeat):
        u = rng.random((13, BLOCK))
        for style, sub in (
            (
                "base",
                [k for k in NAMES if k not in ("round", "uniform", "steep", "high-e")],
            ),
            ("round", ["round"]),
            ("uniform", ["uniform"]),
            ("steep", ["steep"]),
            ("high", ["high-e"]),
        ):
            shape = "thermal" if style in ("base", "steep") else style
            size = "steep" if style == "steep" else "log"
            src = parent(u, shape, size, inst["base"], rng)
            stage = {}
            for k in sub:
                cells, total = collect(
                    k,
                    side,
                    src,
                    weights,
                    inst,
                    view,
                    check=k == "base" or j in (0, 1),
                    stage=stage,
                )
                counts[k] += total
                z[k].append(cells)
        if trace and (j + 1) % 16 == 0:
            print("stress", side, j + 1, flush=True)
    rows = {}
    for name in NAMES:
        cells = np.concatenate(z[name], axis=1)
        n = cells.shape[1]
        require(n == counts[name][1] and n >= GROUP, "members")
        groups = n // GROUP
        draws = rng.normal(size=(len(RULES), groups))
        results = {}
        for i, key in enumerate(RULES):
            scores, limit = controls[key]
            column = cells[i]
            require(column.min() >= -1 and column.max() < len(scores) - 1, "absence")
            sums = scores[column[: groups * GROUP]].reshape(groups, GROUP).sum(axis=1)
            hits = int(((sums + limit["tau"] * draws[i]) >= limit["threshold"]).sum())
            if side:
                upper = (
                    1.0
                    if hits == groups
                    else min(
                        1.0, float(beta.isf(DELTA, hits + 1, groups - hits)) + 1e-9
                    )
                )
                results[key] = dict(hits=hits, upper=upper)
            else:
                lower = (
                    0.0
                    if hits == 0
                    else max(
                        0.0, float(beta.ppf(DELTA, hits, groups - hits + 1)) - 1e-9
                    )
                )
                results[key] = dict(hits=hits, lower=lower)
        rows[name] = dict(
            counts=counts[name].tolist(),
            groups=groups,
            last=n - groups * GROUP,
            record=sha(cells.tobytes()),
            tests=results,
        )
        print(
            name,
            counts[name].tolist(),
            groups,
            [r["hits"] for r in results.values()],
            flush=True,
        )
    return dict(arm=side, seed=seed, n=BLOCK * repeat, rows=rows)


def load_controls():
    scores = lookups("long")
    estimates = load("prices")["long"]
    return {k: (scores[k], estimates[k]["at"][0]) for k in RULES}


def opponent():
    raw = np.asarray(load("rules")["opponents"]["transfer"])
    require(
        raw.shape == (2, 84, 25)
        and raw.min() >= 0
        and np.max(abs(raw.sum(axis=2) - 1)) < 1e-10,
        "opponents",
    )
    raw[:, :, 1:] *= 0.965
    raw[:, :, 0] = 1 - raw[:, :, 1:].sum(axis=2)
    return raw
