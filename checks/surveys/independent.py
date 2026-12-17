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
from loading import acoustic_file
from geometry import samples
from loading import load
from trial import grid
from rivals import dual, dual_geometry
from scipy.sparse import csr_matrix
from scipy.optimize import lsq_linear

RULER = 299792.458 / 70 / 147
Z = np.array([0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.33])
mu0 = 0.02244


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
        if case["law"] == "shared":
            ratio = np.exp(0.23 * np.log(m / 0.3) + 0.13 * np.log(b / mu0))
            mat = np.array([[1221.7, -42.219], [-42.219, 9.896]]) * 1e-9
            extras = np.linalg.solve(
                np.linalg.cholesky(mat), [(m - 0.3) * 0.49, b - mu0]
            )
        elif case["law"] == "matter":
            extras = [(m - 0.30) / case["tau"]]
        else:
            require(case["law"] == "none", "law")
        return ba * ratio - tb, 5 * np.log10(va / tv), np.array(extras)

    return shift


def acoustic(metric):
    if metric == "release":
        # Original order with the final radial ratio first.
        V = np.array(
            [
                [float(k) for k in line.split()]
                for line in acoustic_file().splitlines()
                if line.strip()
            ]
        )
        swap = np.r_[np.arange(11), 12, 11]
        return V, swap
    require(metric == "paper", "BAO")
    return np.array(bao.covariance(metric, True), float), np.arange(13)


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


def columns(labels):
    unique, order = np.unique(labels, return_index=True)
    return np.column_stack([labels == a for a in unique[np.argsort(order)]]).astype(
        float
    )


class Whitening:
    """Build a separate whitened observation directly from the covariance."""

    def __init__(self, p, c, z, g, ids, mode):
        self.mode = mode
        self.p = p
        self.c = c
        self.z = z
        self.x = columns(g)
        y = z <= 0.10
        if mode == "common":
            self.x = np.ones((len(c), 1))
        elif mode == "step":
            self.x = columns(y)
        elif mode == "both":
            if any(len(set(y[col > 0])) == 2 for col in self.x.T):
                self.x = np.column_stack([self.x, y])
        if mode == "diagonal":
            self.L = np.sqrt(c.diagonal())
            self.simple = lambda d: d / self.L[:, None]
        elif mode in ("means", "innovations"):
            # Independent construction using key incidence H and the full precision.
            _, j = np.unique(ids, return_inverse=True)
            self.H = H = csr_matrix((np.ones(len(p)), (np.arange(len(p)), j)))
            if mode == "means":
                self.small = H.T @ (H.T @ c).T
                self.sums = H.T.__matmul__
            else:
                self.hp = H.T @ p
                self.small = H.T @ self.hp.T
                self.sums = self.hp.__matmul__
            self.L = cholesky(self.small, lower=True)
            self.simple = lambda d: solve_triangular(self.L, self.sums(d), lower=True)
        else:
            self.L = cholesky(c, lower=True)
            self.simple = lambda d: solve_triangular(self.L, d, lower=True)
        self.design = self.simple(self.x)

    def whiten(self, case, ac, sn):
        b, perm = acoustic(case["metric"])
        a = solve_triangular(cholesky(b, lower=True), ac[perm], lower=True)
        F = self.design
        M = self.simple(sn)
        r = case["rho"]
        if r:
            left, right = self.z <= 0.1, (self.z > 0.35) & (self.z <= 0.70)
            d = left / left.sum() - right / right.sum()
            v = self.L.T @ d
            v /= np.linalg.norm(v)
            # Conditional distribution of the volume coordinate given the candle noise.
            S = math.sqrt(1 - r * r)
            a[0] = (a[0] - r * v @ M) / S
            M = np.vstack([M, a[:1]])
            F = np.vstack([F, -r * v @ F / S])
            a = a[1:]
        e = case["radius"]
        if e:
            U = np.column_stack([F.sum(axis=1), F])
            bound = np.r_[np.inf, np.full(F.shape[1], 2 * e)]
            out = []
            for d in M.T:
                val = lsq_linear(
                    U, -d, bounds=(-bound, bound), method="bvls", tol=1e-13
                )
                require(val.success and val.optimality < 1e-7, "box solver")
                out.append(val.x[0] + np.clip(val.x[1:], -2 * e, 2 * e))
            beta = np.transpose(out)
        else:
            beta, _, rank, _ = np.linalg.lstsq(F, -M, rcond=1e-12)
            require(rank == F.shape[1], "nuisance rank")
        return a, M + F @ beta, beta

    def completion(self, sn, beta):
        # An upper Gram needs a true feasible mean, not a lower estimate from projection.
        d = sn + self.x @ beta
        if self.mode == "means":
            t = self.sums(d)
            sol = np.linalg.solve(self.small, t)
            y = self.c @ (self.H @ sol)
            delta = t - self.sums(y)
            y += self.H @ (delta / np.asarray(self.H.sum(axis=0)).T)
            require(np.max(abs(self.sums(y) - t)) < 1e-10, "mean completion")
            return y
        if self.mode == "innovations":
            sol = np.linalg.solve(self.small, self.sums(d))
            y = self.H @ sol
            require(np.linalg.norm(self.hp @ (y - d)) < 1e-9, "normal residual")
            return y
        return d


def original():
    ids, g, z, _, p = load()
    c = np.linalg.inv(p)
    require(np.linalg.norm(c @ p - np.eye(len(c)), ord=np.inf) < 1e-7, "inverse")
    return ids, g, z, p, (c + c.T) / 2


def ceiling(G, weights):
    # Cover the exact common Gram by adding a small diagonal. Either integration is checked.
    M = 0.5 * (G + G.T) + np.eye(2) * 0.00005
    uvh = dual_geometry(M)
    require(min(uvh) > 0.3 and min(weights) > 0 and max(weights) < 8, "integral bounds")
    a = dual(M, weights)
    b = mirrored(M, weights)
    require(abs(a - b) < 1e-8, "independent integral")
    return a + 1e-5, abs(a - b), list(uvh)


def gram_up(S, mask, exp, whitened, ac, extra, case, beta, p):
    y = exp.completion(S, beta)
    if case["offsets"] == "diagonal":
        sn = y.T @ (y / exp.c.diagonal()[:, None])
    else:
        u = np.zeros((len(mask), 2))
        u[mask] = y
        if not mask.all():
            u[~mask] = np.linalg.solve(
                p[np.ix_(~mask, ~mask)], -p[np.ix_(~mask, mask)] @ y
            )
        require(abs(u).max() < 0.20, "completion range")
        sn = u.T @ p @ u
    if case["rho"]:
        require(mask.all() and case["offsets"] == "survey", "scope")
        # Recompute the cross block on the uncompressed original observation.
        z = exp.z
        left, right = z <= 0.10, (z > 0.35) & (z <= 0.70)
        v = left / left.sum() - right / right.sum()
        contrast = v @ y / np.sqrt(v @ exp.c @ v)
        r = case["rho"]
        v0 = (whitened[0] - r * contrast) / np.sqrt(1 - r * r)
        whitened = np.vstack([v0, whitened[1:]])
    return sn + whitened.T @ whitened + extra.T @ extra


def verify(rows):
    ids, g, z, p, c = original()
    counts = Counter()
    cases = {}
    mask_map = samples(ids, z)
    unique, multiplicities = np.unique(ids, return_counts=True)
    repeats = np.isin(ids, unique[multiplicities > 1])
    mask_map.update(
        unrepeated=~repeats,
        perfect=mask_map["all"],
        tied=mask_map["all"],
        split=mask_map["all"],
    )
    for name, mask in mask_map.items():
        if not any(row["case"]["sample"] == name for row in rows.values()):
            continue
        groups = g
        if name in ("perfect", "tied"):
            # Rebuild connectivity by transitive closure of every pair.
            incidence = columns(g)
            labels = {}
            for i, key in enumerate(ids if name == "perfect" else z):
                labels.setdefault(key, set()).add(int(incidence[i].argmax()))
            linked = np.eye(incidence.shape[1], dtype=bool)
            for group in labels.values():
                linked[np.ix_(list(group), list(group))] = True
            for h in range(len(linked)):
                linked |= np.outer(linked[:, h], linked[h])
            groups = linked.argmax(axis=1)[incidence.argmax(axis=1)]
            require(
                len(set(groups)) == (9 if name == "perfect" else 4),
                "alternative components",
            )
        if name == "split":
            groups = g * 2 + repeats.astype(int)
        zz = np.array(z, float)[mask]
        shift = alternative(zz, grid())
        sub = c[np.ix_(mask, mask)]
        for mode in sorted(
            set(
                r["case"]["offsets"]
                for r in rows.values()
                if r["case"]["sample"] == name
            )
        ):
            model = Whitening(
                p if mask.all() else None, sub, zz, groups[mask], ids[mask], mode
            )
            for key, record in rows.items():
                case = record["case"]
                if case["sample"] != name or case["offsets"] != mode:
                    continue
                pair = record["pair"]
                data = []
                for s in ("up", "down"):
                    require(pair[s]["sign"] == s, "sign label")
                    data.append(shift(pair[s], case))
                    counts["histories"] += 1
                ac, sn, ex = [np.array(v).T for v in zip(*data, strict=True)]
                w, r, beta = model.whiten(case, ac, sn)
                v = np.vstack([w, r, ex])
                G = v.T @ v
                if case["rho"]:
                    b, i = acoustic(case["metric"])
                    w = np.linalg.solve(np.linalg.cholesky(b), ac[i])
                full = gram_up(sn, mask, model, w, ac, ex, case, beta, p)
                err = float(abs(G - full).max())
                require(err < 1e-7, "Gram completion")
                upper = []
                for j, s in enumerate(("up", "down")):
                    y = pair[s]
                    dist = np.sqrt(G[j, j])
                    if "distance" in y:
                        require(abs(dist - y["distance"]) < 1e-7, "distance")
                        single_power(dist, y)
                    upper.append(
                        float(
                            ndtr(np.sqrt(full[j, j] + 0.00005) - 1.6448536269514727)
                            + 1e-5
                        )
                    )
                ans = dict(checked=G.tolist(), completion_error=err, single=upper)
                if case["radius"]:
                    # Two independent pairs. No common-target likelihood claim here.
                    require(
                        np.max(np.ptp(beta, axis=0)) <= 4 * case["radius"] + 1e-14,
                        "centered box",
                    )
                if record.get("joint"):
                    require(abs(G - record["G"]).max() < 1e-7, "Gram check")
                    w = record["joint"]["weights"]
                    require(
                        abs(mirrored(G, w) - record["joint"]["initial_dual"]) < 1e-8,
                        "reported joint",
                    )
                    limit, diff, shape = ceiling(full, w)
                    ans.update(joint=limit, integration_error=diff, shape=shape)
                    counts["duals"] += 1
                cases[key] = ans
    require(set(cases) == set(rows), "records")
    return dict(counts=dict(counts), cases=cases)


def run():
    rows = json.loads(regular(HERE / "rivals.json"))
    for k, v in json.loads(regular(HERE / "sharpened.json")).items():
        rows["joint-" + k] = v
    for k, v in json.loads(regular(HERE / "polished.json")).items():
        rows["polished-" + k] = v
    for k, v in json.loads(regular(HERE / "extremes.json")).items():
        for label, row in v.items():
            if row is not None:
                row["case"]["sample"] = "split" if k == "without-link" else k
                rows[k + "-" + label] = row
    return verify(rows)
