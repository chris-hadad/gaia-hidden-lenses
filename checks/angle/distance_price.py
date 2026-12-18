"""What control of the target distance would preserve a positive answer?"""

import numpy as np
from common import require
from corner import wedge
from neighbors import loss
from early import UNIT
from bounded import blend
from independent import CrossCheck
from likelihood import certified


# Target levels strictly inside the advertised Mpc bands. A smooth transition can
# approach these positive plateaux from the exact analytic prefix inside each band.
FAILURES = {
    "scaled-paper": (0.64, 0.3137, 0.000616, 0.263808, [0.54982, 2.32375], 5.0),
    "integrated-release": (0.27, 0.474, 0.00108, 0.442659, [0.55578, 2.31886], 13.0),
}


def upper(sky, rows):
    cross = CrossCheck(sky)
    out = {}
    for key, (mix, t, up, down, w, price) in FAILURES.items():
        law, metric = key.split("-")
        base = sky.target(law)
        target = sky.target(law, t, t)
        delta = UNIT * (base.tail - target.tail)
        pair = blend(rows[key + "-none"], rows[key + "-local"], mix)
        for r, v in zip(("up", "down"), (up, down), strict=True):
            pair[r].update(v=v, e=v)
        g, errors = cross.complete(pair, law, metric, "local", t, alternate=True)
        bound = certified(g, w)
        require(
            0.001 < price - delta < 0.02 and bound["dual"] < 0.8, "changed distance"
        )
        detail = sky.report(pair, law, metric, "local", (t, t))
        out[key] = dict(
            ceiling=bound,
            errors=errors,
            delta=delta,
            cap=price,
            inputs=[mix, t, up, down],
            innovation=detail["innovation"],
            distance=UNIT * (target.prefix + target.tail),
        )
    return out


def lower(sky, law, k, dist, args, base, facets, rule, sharp=False):
    """The same rule. The thresholds do not change when the target moves."""
    c = args[0]
    p, q, x0, y0 = base
    u, v = np.sqrt(p @ c @ p), np.sqrt(q @ c @ q)
    t, h = rule["tilt"][2:]
    corr = p @ c @ q / (u * v)
    ref = sky.target(law)
    d = UNIT * (ref.prefix + ref.tail)
    reports = []
    for delta in (-dist, dist):
        offset = k * ref.t * delta / (d + delta)
        x, y = x0 - offset * p[0], y0 - offset * q[0]
        chance = wedge(-x / u, -y / v, corr, t * v / u, h / u)[0]
        items = []
        for i, facet in enumerate(facets):
            rows, b, partner, rhs, _, _, T, D = facet[:8]
            a, th = (p, x) if not i else (q, y)
            idx = ([1, 3] if sharp else [3]) if i else [2]
            cut = b - offset * a[0]
            other = rhs - offset * partner[0]
            grad = a - rows
            require(
                np.max(abs(np.delete(grad, idx, axis=1))) < 1.0e-10, "shift assumption"
            )
            first = loss(c, a, th, cut, grad, idx)
            second = loss(
                c, a + T * partner, th + T * other + D, cut + T * other + D, grad, idx
            )
            W = np.vstack([a + T * partner, np.eye(5)[idx]])
            W = W / np.sqrt(np.sum((W @ c) * W, axis=1))[:, None]
            cv = W @ c @ partner
            var = partner @ c @ partner - cv @ np.linalg.solve(W @ c @ W.T, cv)
            require(var > 0.10, "shift conditioning")
            strip = min(1.0, 0.399 * D / (T * np.sqrt(var)) + 1.0e-6)
            items.append([first, second * strip])
        # An additional allowance for target ruler drift when q at drag changes.
        padding = (0.00010 if sharp else 0.00030) + (
            0.00003 if law == "integrated" else 0.0
        )
        power = chance - sum(rule["guards"]) - np.sum(items) - padding
        reports.append(
            dict(
                delta=delta,
                shift=offset,
                base=chance,
                loss=items,
                lower=power,
                pad=padding,
            )
        )
    return dict(radius=dist, endpoints=reports, lower=min(r["lower"] for r in reports))
