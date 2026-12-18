"""Forward calculation of complete synthetic differences. No retained offsets or row values."""

import json
from dataclasses import dataclass
import numpy as np

from common import HERE, regular, require
from profiles import Curve, MAG, DENSITY
from trial import grid
from early import L, BEND, STAR, TARGET_B, UNIT, CAP, covariance
from horizons import piece, rulers
from reference import bao
from algebra import basis, Residual


def previous():
    rows = json.loads(regular(HERE.parent / "surveys/polished.json"))
    for k in ("all", "paper", "shared-release", "shared-paper"):
        rows[k]["joint"]["raw"] = rows[k]["joint"]["initial_dual"]
    return {k: rows[k] for k in ("all", "paper", "shared-release", "shared-paper")}


def valid(row, sign, n, scope, minimum=0.288):
    q = np.array(row["levels"], float)
    m, b, v, e = (row[k] for k in ("m", "b", "v", "e"))
    require(
        q.shape == (n,)
        and min(q) > 0
        and max(q) < 5
        and row["sign"] == sign
        and sign in ("up", "down")
        and np.all(np.diff(q) * (1 if sign == "up" else -1) >= 0)
        and np.isfinite([*q, m, b, v, e]).all()
        and minimum <= m <= 0.31
        and 0.020 <= b <= 0.025
        and 0 <= v < 100
        and 0 <= e <= CAP,
        "witness",
    )
    require(scope in ("local", "global", "none"), "scope")
    if scope == "global":
        require(
            (sign == "up" and q[-1] <= v <= e) or (sign == "down" and q[-1] >= v >= e),
            "global order",
        )


@dataclass
class State:
    prefix: float
    rd: float
    rs: float
    tail: float
    t: float
    old: np.ndarray
    new: float

    def report(self):
        return dict(
            prefix_Mpc=self.prefix * UNIT,
            tail_Mpc=self.tail * UNIT,
            drag_Mpc=self.rd,
            photon_Mpc=self.rs,
            t=self.t,
            regression=self.new,
            density_difference=self.old.tolist(),
        )


def angular(prefix, m, b, v, e, law):
    rd, rs, _, _ = rulers(law, m, b, e)
    tail = piece(L, BEND, m, v) + piece(BEND, STAR, m, e)
    return rd, rs, tail, 100 * rs / (UNIT * (prefix + tail))


class Sky:
    def __init__(self, data):
        _, g, z, _, self.p = data
        self.z = np.array(z, float)
        self.x = basis(g)
        self.prof = Residual(self.p, self.x)
        # Last curve entry is just an internal integral at the join. Never a new datum.
        self.curve = Curve(np.r_[self.z, L - 1], grid(), 12)
        self.prefix = self.curve.t[-1]
        require(abs(L - 1 - 2.4) < 1e-14 and self.curve.points[-1] == 2.4, "join")
        C, self.a, self.variance = covariance()
        self.sigma = np.sqrt(self.variance)
        self.V = C[:2, :2]
        self.win = np.linalg.inv(self.V)
        self.full = C
        self.prec = {
            k: np.linalg.inv(np.array(bao.covariance(k, True), float))
            for k in ("release", "paper")
        }
        D = np.diag([1 / 0.49, 1.0])
        require(np.max(abs(D @ self.V @ D - DENSITY)) < 1e-19, "old covariance")

    def target(self, law, vt=None, et=None):
        rd, rs, tail, t = angular(self.prefix, 0.3, TARGET_B, vt, et, law)
        return State(self.prefix, rd, rs, tail, t, np.zeros(2), 0.0)

    def forward(self, row, law):
        m, b, v, e = (row[k] for k in ("m", "b", "v", "e"))
        q = np.asarray(row["levels"])
        rd, rs, gr, gs = rulers(law, m, b, e)
        delta, logi, adj = self.curve.evaluate(q, m, 147 / rd)
        prefix = self.prefix * np.exp(logi[-1] / MAG)
        j, jm, jv = piece(L, BEND, m, v, True)
        k, km, ke = piece(BEND, STAR, m, e, True)
        length = prefix + j + k
        t = 100 * rs / (UNIT * length)
        dx = np.array([0.49 * (m - 0.30), b - TARGET_B])
        state = State(prefix, rd, rs, j + k, t, dx, self.a @ dx)

        def reverse(wa, ws, wd, wt):
            # Independent arguments are q, m,b, v and e. wd uses natural physical units.
            coeff = -wt * t / length
            dq, dm, drag = adj(wa, np.r_[ws, coeff * prefix / MAG])
            x = wt * t * (gs / rs) - drag * (gr / rd)
            x[0] += dm + coeff * (jm + km) + 0.49 * wd[0]
            x[1] += wd[1]
            x[2] += coeff * ke
            return dq, x[0], x[1], coeff * jv, x[2]

        return state, delta + self.curve.T, logi[:-1], reverse

    def assemble(self, pair, law, metric, scope, tail=(None, None), gradient=False):
        y0 = self.target(law, *tail)
        yy, ss, dd, zz, states, funcs = [], [], [], [], [], []
        for sign in ("up", "down"):
            state, y, s, fn = self.forward(pair[sign], law)
            yy.append(y - self.curve.T * (147 / y0.rd))
            ss.append(s)
            dd.append(state.old)
            zz.append((state.t - y0.t - state.new) / self.sigma)
            states.append(state)
            funcs.append(fn)
        y, s, d = np.array(yy).T, np.array(ss).T, np.array(dd).T
        z = np.array(zz) if scope != "none" else np.zeros(2)
        wy = self.prec[metric] @ y
        ws, beta = self.prof.apply(s)
        a = s + self.x @ beta
        if law == "fixed":
            require(scope == "none" and not np.any(d[1]), "separate control")
            wd = d * np.array([1 / (0.49 * 0.00225) ** 2, 0])[:, None]
        else:
            wd = self.win @ d
        matrices = [y.T @ wy, a.T @ ws, d.T @ wd, np.outer(z, z)]
        G = sum(matrices)
        if gradient:

            def back(weights):
                out = []
                for j, fn in enumerate(funcs):
                    w = weights[:, j]
                    t = z @ w / self.sigma
                    out.append(fn(wy @ w, ws @ w, wd @ w - t * self.a, t))
                return out

            return G, back
        return G, matrices, states, y0, z, a, y, d

    def report(self, pair, law, metric, scope, tail=(None, None)):
        for sign in ("up", "down"):
            valid(pair[sign], sign, self.curve.n, scope)
        g, blocks, states, center, z, a, y, d = self.assemble(
            pair, law, metric, scope, tail
        )
        require(np.max(abs(g - g.T)) < 1e-9 and np.max(abs(a)) < 0.2, "Gram range")
        return dict(
            G=g.tolist(),
            parts=[k.tolist() for k in blocks],
            target=center.report(),
            rivals=[s.report() for s in states],
            max_completed_mag=float(np.max(abs(a))),
            innovation=z.tolist(),
        )
