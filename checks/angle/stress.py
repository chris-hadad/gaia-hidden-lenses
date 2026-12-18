"""Direct synthetic stress of the protected rules. Trial counts never certify coverage."""

import numpy as np

from accuracy import check_scores
from profiles import Curve
from early import TARGET_B
from scale import BHALF
from common import require
from upper import record
from trial import grid
from integrate_rule import diagnostic

SEED = 2026121805
COUNT = 512
DRAWS = 32768


def histories(n, sign, mode, refined):
    rng = np.random.default_rng(SEED + (sign == "down"))
    for i in range(COUNT):
        if i < 16:
            c = [
                1e-8,
                0.1,
                0.401,
                0.419,
                0.52,
                0.70,
                0.710,
                0.78,
                0.9,
                1.0,
                1.3,
                1.92,
                2.0,
                5.0,
                100.0,
                2000.0,
            ][i]
            q = np.full(n, c)
        elif i < 208:
            b = rng.uniform(0.1, 1.7) if i % 3 else 10 ** rng.uniform(-8, 1)
            q = np.full(n, b)
            for _ in range(1 + i % 8):
                q[rng.integers(1, n) :] += (
                    rng.choice([0.1, 0.5, 2.0, 1e-7]) * rng.uniform()
                )
            if sign == "down":
                q = q[::-1]
        elif i < 352:
            # Very different successive heights, including isolated changes at radial positions.
            q = np.sort(10 ** rng.uniform(-5, 3, n))
            if sign == "down":
                q = q[::-1]
        else:
            p = refined[
                ("scaled", "integrated")[i % 2]
                + "-"
                + ("paper", "release")[i % 3 > 0]
                + "-"
                + mode
            ]["pair"][sign]
            q = np.array(p["levels"]) * rng.uniform(0.97, 1.03)
        m = rng.uniform(0.28, 0.31)
        b = TARGET_B + rng.uniform(-0.00062, 0.00062)
        if i % 20 == 0:
            m = 0.28
        if i % 20 == 1:
            m = 0.31
        if i % 17 == 0:
            b = 0.020
        if i % 17 == 1:
            b = 0.025
        if i % 17 == 2:
            b = TARGET_B - BHALF
        if i % 17 == 3:
            b = TARGET_B + BHALF
        e = rng.uniform(0.001, 2)
        v = 10 ** rng.uniform(-6, 4)
        if mode == "global":
            if sign == "up":
                q = np.minimum(q, 2.0)
                e = rng.uniform(q[-1], 2)
                v = rng.uniform(q[-1], e)
            else:
                e = min(e, q[-1])
                v = rng.uniform(e, q[-1])
        yield dict(sign=sign, m=m, b=b, levels=q, v=v, e=e)


def panel(sky, status, law, sign):
    raw = record("refined")
    curve = Curve([0.1, 0.2], grid(), order=16)
    bgs = Curve([0.1, 0.2], order=16)

    def cumulative(t, levels, m):
        h = (m * t.cube + t.r + np.array(levels)[t.pos, None]) ** (-0.5)
        return (t.w * h).sum(axis=1).cumsum()[t.i]

    ceiling = cumulative(bgs, np.full(bgs.n, 0.41), 0.31)[0]
    floors = np.array(
        [
            cumulative(bgs, np.full(bgs.n, u), 0.28)[1]
            for u in np.arange(520, 1301) / 1000
        ]
    )
    signals = []
    for r in histories(sky.curve.n, sign, status, raw):
        m, b, q, v, e = (r[k] for k in ("m", "b", "levels", "v", "e"))
        require(
            np.min(q) > 0
            and np.min(np.diff(q) * (1 if sign == "up" else -1)) >= 0
            and 0.28 <= m <= 0.31
            and 0.020 <= b <= 0.025,
            "stress profile",
        )
        if status == "global":
            require(
                q[-1] <= v <= e <= 2 if sign == "up" else q[-1] >= v >= e > 0,
                "extension",
            )
        st, y, s, _ = sky.forward(r, law)
        short, middle = cumulative(curve, q, m)
        a = short * np.sqrt(m / 0.31)
        z = middle * np.sqrt(m / 0.28)
        height = 0.31 / m * q[curve.rad[-1]] + (0.31 / m - 1) * 0.00009 * 3.33**4
        guard = -1
        if b < TARGET_B - BHALF:
            guard = 4
        elif b > TARGET_B + BHALF:
            guard = 5
        elif sign == "up":
            if a >= ceiling:
                guard = 0
            elif height >= 5:
                guard = 1
        elif z >= floors[0]:
            guard = 2
        elif z <= floors[-1]:
            guard = 3
        u = np.clip(np.searchsorted(-floors, -z) - 1, 0, 779)
        j = np.clip(np.floor((m - 0.28) / 0.00005), 0, 599)
        k = np.clip(np.floor((b - (TARGET_B - BHALF)) / 0.00025), 0, 4)
        signals.append(
            (
                y,
                s,
                [0.49 * (m - 0.30), b - TARGET_B, st.t],
                guard,
                int(j),
                int(u),
                int(k),
            )
        )
    return tuple(np.asarray(v) for v in zip(*signals, strict=True))


def expand(args, terms, sky, c, metric):
    a, s, h, early, gw, *other = terms
    basis = np.zeros((1, 13))
    basis[0, 1:3] = gw
    aa = np.vstack([a, basis, -np.eye(13)[-1]])
    ss = np.vstack([s, early, np.zeros(len(c))])
    hh = np.vstack([h, np.zeros((2, 3))])
    if other:
        aa = np.vstack([aa, np.zeros(13)])
        ss = np.vstack([ss, other[0]])
        hh = np.vstack([hh, np.zeros(3)])
    cov = (
        aa @ np.linalg.solve(sky.prec[metric], aa.T)
        + ss @ c @ ss.T
        + hh @ sky.full @ hh.T
    )
    require(
        np.max(abs(cov[:5, :5] - args[0])) < 1e-9
        and np.max(abs(sky.x.T @ ss.T)) < 1e-8,
        "signals",
    )
    view = np.eye(len(cov))
    guards = np.stack(
        [view[5], view[6], -view[3], -view[-1 if other else 4], -view[1], view[1]]
    )
    guards /= np.sqrt(np.diag(guards @ cov @ guards.T))[:, None]
    return aa, ss, hh, cov, guards


def envelope(slopes, intercepts, x):
    # Minimum of affine functions. Keep only lines with a nonempty active interval.
    order = np.lexsort((intercepts, -slopes))
    hull = []
    for j in order:
        m, b = slopes[j], intercepts[j]
        if hull and m == hull[-1][0]:
            continue
        while hull:
            a, d, pos = hull[-1]
            cross = (b - d) / (a - m)
            if cross > pos:
                break
            hull.pop()
        hull.append((m, b, cross if hull else -np.inf))
    m, b, t = np.array(hull).T
    i = np.searchsorted(t, x, side="right") - 1
    answer = m[i] * x + b[i]
    test = np.min(slopes[:, None] * x[:100] + intercepts[:, None], axis=0)
    require(np.max(abs(answer[:100] - test)) < 1e-9, "minimum")
    return answer


def simulate(args, base, facets, cov, guards, axes, points, seed):
    rng = np.random.default_rng(seed)
    P, Q, cp, cq = base
    totals = []
    for mean in points:
        draw = rng.standard_normal((DRAWS, len(cov))) @ np.linalg.cholesky(cov).T + mean
        g = draw @ guards.T
        take = np.all(g < np.array(args[-1]["guard_gaps"]) - 0.0001 - 1.644854, axis=1)
        y = draw[:, :5]
        for i, facet in enumerate(facets):
            rows, c, partner, b, _, _, t, d = facet[:8]
            val = y @ partner - b
            for j in range(1 if i == 0 or axes is None else 5):
                K = (
                    np.s_[:]
                    if i == 0 or axes is None
                    else np.s_[j * 780 : (j + 1) * 780]
                )
                B = rows[K]
                direction = np.eye(5)[2 if i == 0 else 3]
                if axes is not None and i:
                    direction = direction + np.eye(5)[1] * axes[j]
                slope = B[:, 2 if i == 0 else 3]
                fixed = B[0] - slope[0] * direction
                require(
                    np.max(abs(B - fixed - np.outer(slope, direction))) < 1e-9,
                    "row basis",
                )
                act = y @ fixed + envelope(slope, -c[K], y @ direction)
                require(
                    np.max(abs(act[:100] - np.min(y[:100] @ B.T - c[K], axis=1)))
                    < 1e-8,
                    "full decision",
                )
                take &= (act > 0) & (val > 0) & (act + t * val > d)
        totals.append(int(np.sum(take)))
    return totals


class Checker:
    def __init__(self):
        self.counter = 0
        self.cache = {}

    def execute(self, workspace, case, rule, args, terms, base, facets, axes=None):
        sky, c, table = workspace
        provenance = check_scores(workspace, case, args, terms)
        a, s, h, cov, guards = expand(args, terms, sky, c, case["metric"])
        law = case["law"]
        scope = case["scope"]
        mode = "global" if scope == "global" else "local"
        tv = case["tv"]
        center = sky.target(law, tv, tv)
        ref = 147 / center.rd * sky.curve.T
        results = []
        points = [np.zeros(len(cov))]
        for i, sign in enumerate(("up", "down")):
            key = mode, law, sign
            if key not in self.cache:
                self.cache[key] = panel(sky, *key)
            Y, S, D, guard, j, u, k = self.cache[key]
            mu = (Y - ref) @ a.T + S @ s.T + (D - [0, 0, center.t]) @ h.T
            skip = guard >= 0
            g = (mu @ guards.T)[skip, guard[skip]] - np.array(args[-1]["guard_gaps"])[
                guard[skip]
            ]
            cols, rhs = args[i + 1]
            which = j if i == 0 else (u if axes is None else u + 780 * k)
            inside = ~skip
            gap = rhs[which] - np.sum(cols[which] * mu[:, :5], axis=1)
            require(min(g) > -1e-6 and min(gap[inside]) > -1e-7, "sampled support")
            results.append(
                dict(
                    n=len(guard),
                    outer=int(skip.sum()),
                    margin=float(min(gap[inside])),
                    guard_margin=min(g),
                )
            )
            state, y, d, _ = sky.forward(case["pair"][sign], law)
            points.append(
                a @ (y - ref) + s @ d + h @ np.r_[state.old, state.t - center.t]
            )
        if args[4]:
            points.append(points[0] + args[4] * np.eye(len(cov))[0])
        self.counter += 1
        seed = SEED + 100 + self.counter
        totals = simulate(args, base, facets, cov, guards, axes, points, seed)
        whole = diagnostic(args, rule, base, facets)
        require(
            all(abs(t / DRAWS - 0.82) < 0.06 for t in [totals[0], *totals[3:]])
            and max(totals[1:3]) / DRAWS < 0.06,
            "simulation check",
        )
        return dict(
            support=results,
            draws=DRAWS,
            count=totals,
            seed=seed,
            conditioning=provenance,
            target_integral=whole,
        )

    def standard(self, workspace, case, rule, args, terms, base, facets):
        return self.execute(workspace, case, rule, args, terms, base, facets)

    def sharp(self, workspace, case, rule, meta, args, terms, base, facets):
        return self.execute(
            workspace, case, rule, args, terms, base, facets, meta["auxiliary_loading"]
        )
