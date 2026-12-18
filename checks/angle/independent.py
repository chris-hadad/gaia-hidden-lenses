"""A second distance and precision calculation, using scale factor for the prefix and tail."""

from decimal import Decimal
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import cholesky, solve_triangular
from common import require
from trial import grid
from reference import bao

U = 299792.458 / 70
WAVES = [0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.33]
R = 0.00009
BARY = 0.02244
A = [1061.0, 1091.0]


def rate(a, m, level):
    residual = 0.69991 * a**2.7 * math.exp(3.6 * (1 - a)) if level is None else level
    return (R + m * a + residual * a**4) ** (-0.5)


def integral(lo, hi, m, level):
    return quad(
        rate, 1 / hi, 1 / lo, args=(m, level), epsabs=3e-14, epsrel=3e-14, limit=120
    )[0]


def acoustic(law, m, b, e):
    if law == "fixed":
        return 147.0, 147 / 1.02
    if law == "scaled":
        rad = 147 * math.exp(-0.23 * math.log(m / 0.30) - 0.13 * math.log(b / BARY))
        return rad, rad / 1.02
    require(law == "integrated", "ruler law")
    gamma = 0.49 * R / (1 + 0.875 * math.pow(4 / 11, 4 / 3) * 3.044)

    # Integral over x from epoch to infinity, split geometrically for convergence.
    def speed(x):
        q = (
            0.69991 * math.exp(-2.7 * math.log(x) + 3.6 * (1 - 1 / x))
            if e is None
            else e
        )
        return U / math.sqrt(
            3 * (m * x**3 + R * x**4 + q) * (1 + 0.75 * b / (gamma * x))
        )

    def cell(x, z):
        return quad(speed, x, z, epsabs=1e-13, epsrel=2e-13)[0]

    knots = [A[1] * 4**j for j in range(12)]
    # In the last piece use the reciprocal scaled to [0,1] to avoid tail loss.
    last = knots[-1]
    r = math.fsum(cell(lo, hi) for lo, hi in zip(knots[:-1], knots[1:], strict=True))
    r += quad(lambda t: speed(last / t) * last / t**2, 0.0, 1.0, epsabs=1e-15)[0]
    return r + cell(*A), r


def check_shape(t, sign, scope):
    def dec(x):
        v = Decimal(str(x))
        require(v.is_finite(), "finite")
        return v

    q = list(map(dec, t["levels"]))
    m, b, v, e = map(dec, (t["m"], t["b"], t["v"], t["e"]))
    require(sign == t["sign"] and len(q) == 40 and sign in ("up", "down"), "profile")
    require(
        0 < min(q)
        and max(q) < 5
        and dec(".288") <= m <= dec(".31")
        and dec(".020") <= b <= dec(".025"),
        "bounds",
    )
    require(0 <= e <= 2 and 0 <= v < 100, "tail level")
    require(scope in ("none", "global", "local"), "continuation")
    seq = q + [v, e] if scope == "global" else q
    require(seq == sorted(seq, reverse=sign == "down"), "order")


def order():
    # Index the two kinds of atoms explicitly at each break.
    ends = sorted(set([*grid(), *WAVES, 2.4]))
    cells = []
    points = []
    for x in ends:
        cells.append(len(cells) + len(points))
        if x in WAVES:
            points.append(len(cells) + len(points))
    return ends, np.array(cells), np.array(points)


class Late:
    def __init__(self, z):
        ends, cells, self.rad = order()
        nodes = sorted(set([*z, *ends, *(j / 50 for j in range(1, 120))]))
        starts = np.r_[0.0, nodes[:-1]]
        self.at = cells[np.searchsorted(ends, 0.5 * (np.array(nodes) + starts))]
        self.size = len(nodes)
        self.candles = np.searchsorted(nodes, z)
        self.ba = np.searchsorted(nodes, WAVES)
        self.xa = 1 / (1 + np.array(WAVES))
        idx = np.arange(len(nodes))
        require(
            np.all(np.array(nodes)[self.candles] == z)
            and np.all(np.array(nodes)[self.ba] == WAVES)
            and np.max(nodes) == 2.4
            and len(idx) == len(self.at),
            "support",
        )
        width = (nodes - starts) / ((1 + starts) * (1 + np.array(nodes)))
        v, w = np.polynomial.legendre.leggauss(18)
        self.weight = 0.5 * width[:, None] * w
        self.a = (1 / (1 + np.array(nodes)))[:, None] + width[:, None] * (1 + v) / 2
        self.ref, self.turn, self.end = self.integrate(0.30, None)

    def integrate(self, m, q):
        def fn(a, levels):
            val = 0.69991 * np.exp(3.6 * (1 - a)) * a**2.7 if q is None else q[levels]
            return 1 / np.sqrt(m * a + R + val * a**4)

        run = (self.weight * fn(self.a, self.at[:, None])).sum(axis=1).cumsum()
        y = run[self.ba]
        H = self.xa**2 * fn(self.xa, self.rad)
        return (
            np.r_[
                (0.295 * y[0] ** 2 * H[0]) ** (1 / 3),
                np.stack((y[1:], H[1:]), axis=1).ravel(),
            ],
            run[self.candles],
            run[-1],
        )

    def means(self, r, law):
        m, b, v, e = (r[k] for k in ("m", "b", "v", "e"))
        if "levels" in r:
            y, s, p = self.integrate(m, np.array(r["levels"]))
        else:
            y, s, p = self.ref, self.turn, self.end
        rd, rs = acoustic(law, m, b, e)
        tail = integral(3.4, 11.0, m, v) + integral(11.0, 1091.0, m, e)
        ang = 100 * rs / U / (tail + p)
        return (
            U / rd * y,
            5 * np.log10(s / self.turn),
            np.array([ang, b, 0.49 * m]),
            [U * p, U * tail, rd, rs],
        )


def released():
    from loading import acoustic_file

    return np.array(
        [
            [float(t) for t in line.split()]
            for line in acoustic_file().splitlines()
            if line.strip()
        ]
    )


class CrossCheck:
    def __init__(self, sky):
        self.sky = sky
        self.late = Late(sky.z)
        self.c = np.linalg.inv(sky.p)
        require(
            np.linalg.norm(self.c @ sky.p - np.eye(len(self.c)), ord=np.inf) < 1e-9,
            "independent inverse",
        )
        self.l = cholesky((self.c + self.c.T) / 2, lower=True)
        self.design = solve_triangular(self.l, sky.x, lower=True)
        self.bao = {
            k: np.linalg.cholesky(C)
            for k, C in (
                ("release", released()),
                ("paper", np.array(bao.covariance("paper", True), float)),
            )
        }
        self.E = (
            np.array(
                [
                    [44.434, 4.1749, -79.866],
                    [4.1749, 9.8960, -42.219],
                    [-79.866, -42.219, 1221.7],
                ]
            )
            * 1.0e-9
        )
        require(
            np.array_equal(self.E, self.E.T)
            and np.max(abs(self.E[::-1, ::-1] - sky.full)) < 1.0e-20,
            "early law",
        )
        self.rank = sky.x.shape[1]

    def complete(self, pair, law, metric, scope, tv=None, alternate=False):
        require(metric in ("release", "paper"), "error definition")
        if alternate:
            require(scope == "local" and 0 < tv <= 2, "alternative target plateau")
        elif tv is not None and scope == "none":
            require(tv == 0.5, "common early tail")
        elif tv is not None:
            require(
                scope == "global"
                and abs(tv - 0.69991 * 3.4 ** (-2.7) * math.exp(3.6 * (1 - 1 / 3.4)))
                < 1e-15,
                "target end",
            )
        a, s, r, t = self.late.means(dict(m=0.30, b=BARY, v=tv, e=tv), law)
        coords = []
        for sign in ("up", "down"):
            check_shape(pair[sign], sign, scope)
            coords.append(self.late.means(pair[sign], law))
        y, h, d, k = (np.array(v).T for v in zip(*coords, strict=True))
        Y = y - a[:, None]
        H = h - s[:, None]
        D = d - r[:, None]
        u = solve_triangular(self.l, H, lower=True)
        beta, _, rank, _ = np.linalg.lstsq(self.design, -u, rcond=1e-12)
        require(rank == self.rank, "rank")
        u += self.design @ beta
        real = H + self.sky.x @ beta
        require(
            abs(real).max() < 0.20 and np.linalg.norm(self.design.T @ u) < 1e-7,
            "offset solution",
        )
        # Whiten in native order, swapping both final coordinates back.
        b = Y if metric == "paper" else Y[[*range(11), 12, 11]]
        w = solve_triangular(self.bao[metric], b, lower=True)
        if law == "fixed":
            require(scope == "none" and not np.any(D[1]), "fixed measurement")
            g = D[2:] / (0.49 * 0.00225)
        else:
            j = int(scope == "none")
            g = np.linalg.solve(np.linalg.cholesky(self.E[j:, j:]), D[j:])
        G = w.T @ w + u.T @ u + g.T @ g
        raw = w.T @ w + real.T @ self.sky.p @ real + g.T @ g
        alt, blocks, st, ref, z, cand, ratios, delta = self.sky.assemble(
            pair, law, metric, scope, (tv, tv)
        )

        def report(state):
            return [U * state.prefix, U * state.tail, state.rd, state.rs]

        errors = dict(
            gram=float(abs(alt - G).max()),
            completion=float(abs(raw - G).max()),
            magnitudes=float(abs(cand - real).max()),
            ratios=float(abs(ratios - Y).max()),
            distance=float(
                np.max(
                    abs(np.array([report(ref), *map(report, st)]) - np.array([t, *k.T]))
                )
            ),
            angle=float(abs(D[0] - [o.t - ref.t for o in st]).max()),
        )
        require(
            max(errors.values()) < 1e-7
            and errors["ratios"] < 1.0e-10
            and errors["magnitudes"] < 1e-10
            and errors["angle"] < 1e-11,
            "two integrals",
        )
        return raw, errors
