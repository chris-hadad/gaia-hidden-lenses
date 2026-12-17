"""Check every stored pair with a scale-factor integral and explicit whitening of the covariance."""

import json
import math
from collections import Counter

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import ndtr
from scipy.integrate import quad
from common import HERE, regular, require
from reference import bao
from readers import COUNT
from experiment3 import independent_space, coupling
from audit3 import all_masks
from trial import grid

RULER = 299792.458 / 70 / 147
Z = np.array([0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.33])
mu0 = 0.02244


def original():
    from audit3 import load_data

    ids, z, _, p = load_data()
    c = np.linalg.inv(p)
    require(np.linalg.norm(c @ p - np.eye(COUNT), ord=np.inf) < 1e-7, "inverse")
    return ids, z, p, (c + c.T) / 2


def alternative(z, changes):
    # a = 1/(1+z), integrate in one scale-factor cell at a time.
    nodes = np.unique(np.r_[changes, Z, 2.4])
    ix = np.searchsorted(nodes, Z)
    atom = ix + np.arange(7) + 1
    count = len(nodes) + 7
    allz = np.unique(np.r_[z, nodes, np.arange(1, 120) / 50])
    left = np.r_[0.0, allz[:-1]]
    loc = np.searchsorted(nodes, allz) + np.searchsorted(Z, allz)
    t, w = np.polynomial.legendre.leggauss(18)
    span = (allz - left) / ((1 + left) * (1 + allz))
    a = 1 / (1 + allz[:, None]) + span[:, None] * (t + 1) / 2

    def tval(a):
        return 0.69991 * np.exp(3.6 * (1 - a)) * a**2.7

    weight = 0.5 * span[:, None] * w
    r = 1 / (1 + Z)

    def E(m, q, lens):
        direct = np.sqrt(m * r + 0.00009 + lens * r**4)
        radial = r**2 / direct
        v = (weight / np.sqrt(m * a + 0.00009 + q * a**4)).sum(axis=1)
        cum = v.cumsum()
        y = cum[np.searchsorted(allz, Z)]
        raw = np.r_[
            np.cbrt(0.295 * y[0] * y[0] * radial[0]),
            np.stack([y[1:], radial[1:]], axis=1).flatten(),
        ]
        return raw * RULER, cum[np.searchsorted(allz, z)]

    tb, tv = E(0.30, tval(a), tval(r))

    def shift(proposal, case):
        m, b = proposal["m"], proposal["b"]
        q = np.array(proposal["levels"])
        require(
            len(q) == count
            and (0.28 <= case["floor"] <= m <= 0.31)
            and 0.020 <= b <= 0.025
            and min(q) > 0
            and np.max(q) < 5
            and (np.diff(q) * (1 if proposal["sign"] == "up" else -1) >= 0).all(),
            "ordered",
        )
        ba, va = E(m, q[loc, None], q[atom])
        ratio = 1.0
        extras = []
        if case["calibration"] == "shared":
            ratio = np.exp(0.23 * np.log(m / 0.3) + 0.13 * np.log(b / mu0))
            mat = np.array([[1221.7, -42.219], [-42.219, 9.896]]) * 1e-9
            extras = np.linalg.solve(
                np.linalg.cholesky(mat), [(m - 0.3) * 0.49, b - mu0]
            )
        elif case["calibration"] == "matter":
            extras = [(m - 0.30) / 0.00225]
        else:
            require(case["calibration"] == "none", "law")
        return ba * ratio - tb, 5 * np.log10(va / tv), np.array(extras)

    return shift


def acoustic(metric):
    if metric == "release":
        # Original order with the final radial ratio first.
        V = np.array(bao.covariance("release", True), float)
        swap = np.r_[np.arange(11), 12, 11]
        return V[np.ix_(swap, swap)], swap
    require(metric == "paper", "BAO")
    return np.array(bao.covariance(metric, True), float), np.arange(13)


def project(z, c):
    zz = np.array(z, float)
    t = independent_space(c, zz)
    R = cholesky(c, lower=True)
    step = (zz <= 0.1).astype(float)
    if step.any() and not step.all():
        v = solve_triangular(
            R.T, solve_triangular(R, step, lower=True), lower=False
        ) - t.T @ (t @ step)
        aug = np.vstack((t, v / np.sqrt(v @ step)))
    else:
        aug = None

    def fact(d):
        return solve_triangular(R, d, lower=True)

    def read(form, x):
        if form == "full":
            return fact(x)
        if form == "plus":
            require(aug is not None, "step")
            return aug @ x
        require(form == "spline", "form")
        return t @ x

    return read


def residual(read, z, c, d, mode, case):
    # Explicit variance on the selected marginal and cross-block conditioning.
    raw, mag, extra = d
    b, idx = acoustic(case["metric"])
    a = np.linalg.solve(np.linalg.cholesky(b), raw[idx])
    unit = np.ones(len(mag))
    template = (np.array(z, float) <= 0.1).astype(float)
    columns = read(mode, np.stack([mag, unit, template], axis=1))
    d, e, u = columns.T
    shape = d - e * ((d @ e) / (e @ e))
    step = u - e * ((u @ e) / (e @ e))
    delta = 0.0
    if case["step"]:
        cap = 2 * case["step"]
        delta = np.clip(-(shape @ step) / (step @ step), -cap, cap)
        shape += delta * step
    if case["random"]:
        # Direct whitening in the whitened step direction.
        scale = (1 + case["random"] ** 2 * (step @ step)) ** (-0.5)
        shape += step * (scale - 1) * (step @ shape) / (step @ step)
    if case["rho"]:
        v = coupling(z)
        r = case["rho"]
        along = v @ mag / (v @ c @ v) ** 0.5
        a[0] = (a[0] - r * along) / math.sqrt(1 - r * r)
    return np.r_[a, shape, extra], delta


def mirrored(G, weights):
    # Condition on the first likelihood projection, not the difference.
    l1, l2 = weights
    x = math.sqrt(G[0, 0])
    y = G[0, 1] / x
    h = math.sqrt(G[1, 1] - y * y)
    top = (0.5 * x * x - math.log(l1)) / x

    def integrand(z):
        r = 1 - l1 * math.exp(x * z - 0.5 * x * x)
        if r <= 0:
            return 0.0
        t = l2 * math.exp(y * z - 0.5 * y * y)
        v = math.log(r / t) / h + h / 2
        return (
            math.exp(-z * z / 2)
            / math.sqrt(2 * math.pi)
            * (r * ndtr(v) - t * ndtr(v - h))
        )

    return (
        0.05 * (l1 + l2)
        + quad(integrand, -10, top, epsabs=1e-12, epsrel=1e-12, limit=120)[0]
    )


def single_power(dist, record):
    # The one-sided Gaussian power bound uses a separately integrated distance.
    value = math.erfc((1.6448536269514727 - dist) / math.sqrt(2)) / 2
    require(abs(record["power"] - value) < 1e-8, "stored single-rival probability")
    return min(1.0, value + 1e-5)


def recheck():
    ids, z, p, c = original()
    allrows = json.loads(regular(HERE / "histories.json"))
    duals = json.loads(regular(HERE / "dual.json"))
    counts = Counter()
    err = 0.0
    dualerr = 0.0
    lost = {}
    caps = {}
    for key, k in all_masks(ids, z).items():
        zz = np.array(z)[k]
        C = c[np.ix_(k, k)]
        read = project(zz, C)
        shift = alternative(np.array(zz, float), grid())
        for name, case in allrows.items():
            if case["sample"] != key:
                continue
            results = {}
            for sign in ("down", "up"):
                for source, row in case[sign].items():
                    require(row["sign"] == sign, "sign tag")
                    d = shift(row, case["case"])
                    counts["rivals"] += 1
                    if not row["success"]:
                        counts["warnings"] += 1
                    norms = {}
                    for form, ref in row["fixed"].items():
                        vector, step = residual(read, zz, C, d, form, case["case"])
                        dist = np.linalg.norm(vector)
                        err = max(
                            err, abs(dist - ref["distance"]), abs(step - ref["delta"])
                        )
                        bound = single_power(dist, ref)
                        if form == "full":
                            caps[name] = min(caps.get(name, 1.0), bound)
                        if form == source:
                            single_power(dist, row)
                            err = max(err, abs(dist - row["distance"]))
                        results[sign, source, form] = vector
                        norms[form] = dist**2
                        counts["distances"] += 1
                    if "spline" in norms:
                        loss = norms["full"] - norms["spline"]
                        require(loss >= -1e-8, "fixed pair direction")
                        if "plus" in norms:
                            res = norms["full"] - norms["plus"]
                            require(-1e-8 <= res <= loss + 1e-8, "step increment")
                            a, b, _ = d
                            v = read("full", b)
                            w = read("plus", b)
                            require(abs((v @ v - w @ w) - res) < 1e-8, "residual law")
                        else:
                            res = None
                        if key == "all" and source == "full":
                            lost[name + "-" + sign] = [loss, res]
            for form in ("spline", "full"):
                j = name + "-" + form
                if j not in duals:
                    continue
                pair = duals[j]
                X = np.array(
                    [results[s, pair["choices"][s], form] for s in ["up", "down"]]
                )
                H = X @ X.T
                require(np.max(abs(H - pair["gram"])) < 1e-7, "dual inner product")
                val = mirrored(H, pair["multipliers"])
                dualerr = max(dualerr, abs(val - pair["value"]))
                counts["dual"] += 1
    require(
        err < 1e-8 and dualerr < 1e-8 and counts["dual"] == len(duals),
        "replay mismatch",
    )
    return dict(
        counts=dict(counts),
        max_pair_error=err,
        max_dual_error=dualerr,
        squared_loss=lost,
        single_caps=caps,
    )
