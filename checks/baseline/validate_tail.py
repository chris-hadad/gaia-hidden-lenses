"""Re-evaluate the dual inequalities by substituting each quoted upper endpoint."""

from math import log, sqrt
import numpy as np
from .common import require


def check_table(data, S, rec, n):
    a = rec["cap"]
    if not a:
        data = data[:, :1, :]
    x = S * (1 - 2 * rec["arm"])
    raw = np.ascontiguousarray(data.reshape(-1, len(x)) / n)
    t = np.asarray(rec["tilts"])
    h = -log(0.0000005) / n
    eps = sqrt(h / 2) + 3e-8
    counts = raw.sum(axis=1)
    shape = data.shape[:2]
    indicator = np.tile((np.arange(shape[1]) > 0).astype(float) - a, shape[0])
    worst = 0.0
    tests = 0

    def maximum(f, pens, targets):
        require(np.min(pens) >= 0, "multiplier")
        w = raw @ f
        penalty = indicator[:, None] * pens
        return np.max(
            (w - counts[:, None] * (targets + penalty)).reshape(*shape, -1), axis=1
        ).sum(axis=0)

    def check(f, pens, targets, allow):
        nonlocal tests, worst
        left = maximum(f, pens, targets) + (allow + eps * pens)
        # If supremum on the score values alone proves it, no dual needed.
        excess = np.where(targets >= f.max(axis=0), 0.0, left)
        worst = max(worst, float(np.max(excess)))
        require(np.max(excess) <= 2e-11, "dual residual")
        tests += len(excess)

    # Recreate functions in a different order.
    y = x[:, None]
    moment = np.exp(y * t)
    c = np.asarray(rec["upper"]).reshape(-1, 5)
    mu = np.asarray(rec["dual"]).reshape(-1, 5)
    for j, f in enumerate((moment, -moment, y * moment, -y * moment, -y * y * moment)):
        check(f, mu[:, j], c[:, j], eps * (f.max(axis=0) - f.min(axis=0)))
    vcrit = -c[:, 4] / c[:, 0] - (np.maximum(c[:, 2], c[:, 3]) / (-c[:, 1])) ** 2
    require(
        np.all(np.asarray(rec["v"]) <= np.maximum(0.0, vcrit) + 1e-11), "variance floor"
    )

    def second(f, pens, dual, target, cap, rawvalue):
        nonlocal tests
        sq = (f - 1) ** 2
        w = np.ptp(f, axis=0)
        right = maximum(sq, pens, 0) + eps * (sq.max(axis=0) + pens) + w * w * 3e-8
        require(
            np.max(right - cap) < 1e-10 and np.min(right) >= -1e-10, "variance charge"
        )
        s = np.sqrt(2 * cap * h) + w * (2 * h / 3 + 3e-8)
        require(np.max(abs(rawvalue - s)) < 1e-10, "Bernstein")
        tests += len(s)
        return s, w

    if "joint" in rec:
        r = rec["tightening"]
        u = np.asarray(r["mu"])
        top = np.asarray(rec["M"])
        y1, w = second(
            moment,
            u,
            mu[:, 0],
            top,
            np.asarray(r["square"]),
            np.asarray(r["bernstein"]),
        )
        require(np.all(top <= c[:, 0] + 1e-12), "previous")
        check(moment, mu[:, 0], top, np.minimum(y1, w * eps))
        aux = rec["joint"]
        for i, beta in enumerate((0.001, 0.0025, 0.005)):
            require(aux["theta"][i] == beta, "beta")
            f = moment - beta * moment * y**2
            sl = slice(i * len(t), (i + 1) * len(t))
            pf = np.asarray(aux["dual"])[sl]
            ps = np.asarray(aux["square_dual"])[sl]
            top = np.asarray(aux["upper"][i])
            noise, _ = second(
                f,
                ps,
                pf,
                top,
                np.asarray(aux["second"])[sl],
                np.asarray(aux["noise"])[sl],
            )
            check(f, pf, top, noise)
    return dict(checked=tests, largest_positive_residual=worst)


def verify_risk(pair, results):
    # Independent numerical integral, including all frequencies in the tail.
    from scipy.integrate import quad
    from math import pi, exp, sin, hypot, expm1

    trials = 0
    worst = 0.0
    for rec in results:
        if "n" not in rec:
            continue
        n = rec["n"]
        cut = rec["threshold"]
        tau = rec["tau"]
        require(
            tau == 0.75 * pair[0]["width"]
            and pair[0]["score_id"] == pair[1]["score_id"],
            "one score",
        )
        for i, r in enumerate(pair):
            j = rec["indices"][i]
            t, M, v = r["tilts"][j], r["M"][j], r["v"][j]
            R = r["width"]
            choice = rec["method"][i]
            extra = 0.5 * (tau * t) ** 2 + (1 if i else -1) * cut * t

            def integrate(u):
                def fn(s):
                    arg = s / tau
                    h = (
                        0
                        if s > pi * tau / R
                        else -2 * n * u * (sin(R * arg / 2) / R) ** 2
                    )
                    return exp(-s * s / 2 + h) / (pi * hypot(t * tau, s))

                # Supply split points near the origin when the group is large.
                q = pi * tau / R
                z = min(q, 9 * tau / sqrt(tau * tau + n * u))
                value = sum(
                    quad(fn, a, b, epsabs=2e-13, epsrel=1e-12, limit=160)[0]
                    for a, b in [(0, z), (z, q), (q, 16.0)]
                    if a < b
                )
                return value

            if choice:
                beta = (0.001, 0.0025, 0.005)[choice - 1]
                top = r["joint"]["upper"][choice - 1][j]
                _, neg, plus, minus, _ = r["upper"][5 * j : 5 * j + 5]
                C = min(4.5, max(plus, minus) / (-neg)) ** 2

                def B(u):
                    return min(M, top / (1 - beta * (u + C)))

                pivot = (1 - top / M) / beta - C
                edge = max(v, min(pivot, R**2 / 4))
                grid = [v, edge, (v + edge) / 2, R**2 / 4]
                logvalue = max(n * log(B(u)) + log(integrate(u)) + extra for u in grid)
            else:
                logvalue = n * log(M) + log(min(integrate(v), 1.0)) + extra
            worst = max(worst, logvalue - rec["logs"][i])
            require(logvalue <= rec["logs"][i] + 1e-9, "inverse price")
            if i:
                require(rec["power"] <= -expm1(min(0.0, logvalue)) + 1.0e-10, "power")
            else:
                require(exp(logvalue) <= rec["false_alarm"] <= rec["size"], "size")
            trials += 1
    return dict(inverted=trials, largest_violation=worst)
