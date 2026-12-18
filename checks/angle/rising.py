"""Rising support through the last acoustic height and the full photon distance."""

from functools import lru_cache
import numpy as np
from common import require
from profiles import BAO, K, MAG, Curve
from early import TARGET_B, RADIATION, STAR, L
from horizons import mesh
from scale import LOW, HIGH, surfaces, target
from algebra import Residual, marginal
from projection import rounded
from layers import first_cell, geometry

X = 3.33
FLOOR = 0.41
FIRST = 0.10
BINS = (
    FLOOR,
    0.52,
    0.6,
    0.65,
    0.68,
    0.70,
    0.71,
    0.72,
    0.73,
    0.74,
    0.75,
    0.76,
    0.77,
    0.78,
    0.79,
    0.80,
    0.81,
    0.82,
    0.84,
    0.88,
    5.0,
)


def independent_allocation(increments, rad, credit, debit, linear, weight, slope, loc):
    """Check the cumulative-minimum split by direct last-in-first-out matching."""
    book = []
    changes = np.zeros(len(credit) + 1)
    paid = np.zeros(len(credit))
    for j in np.flatnonzero(credit):
        v = credit[j]
        if v > 0:
            book.append((j, v))
            continue
        while book and v < 0:
            start, rate = book.pop()
            amount = min(rate, -v)
            if rate > amount:
                book.append((start, rate - amount))
            v += amount
            changes[start + 1] += amount
            changes[j + 1] -= amount
        if v < 0:
            changes[0] -= v
            changes[j + 1] += v
    for key, value in book:
        paid[key] += value
    paid[loc[1:]] += weight[1::2]
    check = np.cumsum(paid[::-1])[::-1] + slope
    diff = np.sum(
        (abs(check - linear) + abs(np.cumsum(changes[:-1]) - debit))
        * increments
        * (~rad)
    )
    require(
        diff < 1e-8
        and linear[loc[0] + 1] == 0
        and np.array_equal(linear[loc[1:] + 1], weight[2::2]),
        "signed allocation",
    )


def starting_guard(sky, c, metric, law):
    z = sky.z
    early = z <= FIRST
    mid = (z > 0.44) & (z <= 0.58)
    raw = np.zeros(len(z))
    for group in sky.x.T:
        a = early & (group > 0)
        b = mid & (group > 0)
        if a.any() and b.any():
            raw[a] = b.sum() / (a.sum() + b.sum())
            raw[b] = -a.sum() / (a.sum() + b.sum())
    signed = rounded(raw, sky.x)
    require(
        signed[early].min() >= 0
        and signed[mid].max() <= 0
        and signed[early].sum() > 0
        and not np.any(signed[~(early | mid)]),
        "guard",
    )
    s = signed / signed[early].sum()
    u = np.maximum(s, 0)
    v = np.maximum(-s, 0)
    curve = Curve(z, order=12)
    _, d, _ = curve.evaluate(np.full(curve.n, FLOOR), 0.31)
    T = target(law) * curve.T
    tau = T[1] + (z[mid] - 0.51) * T[2]
    f_min = 0.99999 if law == "scaled" else 1.020
    require(f_min < surfaces(law)[2].min() - 0.0001, "scale floor")
    lower = (
        u @ d
        + MAG * np.log(f_min)
        - MAG * v[mid] @ np.log(tau / (K * curve.t[curve.i[mid]]))
    )
    w = MAG * np.array([np.sum(v[mid] / tau), np.sum((z[mid] - 0.51) * v[mid] / tau)])
    C = np.linalg.inv(sky.prec[metric])
    noise = s @ c @ s + w @ C[1:3, 1:3] @ w
    maximum = HIGH * K / np.sqrt(0.31 * X**3 + RADIATION * X**4 + 5)
    return lower / np.sqrt(noise), (T[-1] - maximum) / np.sqrt(C[-1, -1]), s, w


def direction(sky, case, mix, angle, adjust=0.0):
    st = case["pair"]["up"]
    first = sky.z > FIRST
    x = sky.x[first]
    x = x[:, x.sum(axis=0) > 0]
    prof = Residual(marginal(sky.p, first), x)
    mod = case["law"]
    metric = case["metric"]
    t = case["tv"]
    target_state = sky.target(mod, t, t)
    base = 147 / target_state.rd * sky.curve.T
    y0, y, s, _ = sky.forward(st, mod)
    _, other, log, _ = sky.forward(case["pair"]["down"], mod)
    w = -sky.prec[metric] @ (y - base + mix * (other - base))
    v = -prof.apply((s + mix * log)[first])[0]
    # Add distance before the first knot. Minimize the supporting score's local derivative.
    q = st["levels"][sky.curve.rad[0]]
    h = 1 / np.sqrt(st["m"] * 1.295**3 + RADIATION * 1.295**4 + q)
    K1 = K * 147 / y0.rd
    integral = np.sqrt((y[0] / K1) ** 3 / (0.295 * h))
    ya = np.r_[2 * y[0] / (3 * integral), np.tile([K1, 0.0], 6)]
    ys = MAG / (sky.curve.t[sky.curve.i[:-1][first]] * np.exp(s[first] / MAG))
    wa = sky.prec[metric] @ ya
    vs = prof.apply(ys)[0]
    dt = (w @ ya + v @ ys + angle * y0.t / (y0.prefix + y0.tail)) / (wa @ ya + vs @ ys)
    dt += adjust
    w -= dt * wa
    result = np.zeros(len(first), dtype=np.int64)
    result[first] = rounded(v - dt * vs, x)
    require(
        not np.any(result @ sky.x.astype(np.int64)) and w[0] < 0 and abs(w).max() < 45,
        "up direction",
    )
    slope = angle * y0.t**2 / (100 * y0.rs / y0.rd)
    return w, result / 1.0e9, slope, dt


def tail(m, scope):
    # Upper bound on the transformed integral beyond X at the given last point level.
    stop = STAR if scope == "global" else L
    x, w = mesh(X, stop, "z")
    excess = 0.31 * RADIATION * (x**4 - X**4)
    base = 0.31 * x**3 + RADIATION * X**4 + excess / m

    def shifted(p):
        h = 1 / np.sqrt(base + p)
        return K * (w @ h), K * 0.5 * (w @ h**3), K * 0.5 * (w @ (excess * h**3)) / m**2

    constant = 0.0
    gradient = 0.0
    if scope == "local":
        x0, w0 = mesh(L, STAR, "z")
        r = 0.31 * RADIATION * x0**4
        h = 1 / np.sqrt(0.31 * x0**3 + r / m)
        constant = K * (w0 @ h)
        gradient = K * 0.5 * (w0 @ (r * h**3)) / m**2
    require(scope in ("local", "global"), "high support")
    return shifted, constant, np.array([shifted(t)[2] + gradient for t in (5.0, 0.0)])


def problem(curve, first, m, proposed, scope):
    pts, rad, idx, mid, atoms = geometry(curve.z, FIRST)
    count = len(pts)
    j = np.searchsorted(curve.nodes, pts) + np.searchsorted(BAO, pts) + rad.astype(int)
    current = (
        0.31 / m * np.array(proposed)[j] + (0.31 / m - 1) * RADIATION * (1 + mid) ** 4
    )
    current = np.round(current, 5)
    loc = np.searchsorted(pts, BAO)
    high, constant, slopes = tail(m, scope)
    require(
        np.array_equal(pts[idx], curve.z)
        and all(rad[loc + 1])
        and np.array_equal(pts[loc], BAO)
        and rad.sum() == 7
        and pts[-1] == 2.33
        and np.max(np.diff(np.r_[FIRST, pts])) < 0.0250001,
        "atom order",
    )

    @lru_cache(maxsize=1600)
    def evaluate(u):
        a, b = atoms([u])
        v, d, _ = high(u)
        return np.r_[a, v], np.r_[b, d]

    def supports(w, s, slope, lo, hi, f, budget):
        # Nominate an ordered reference. The exact shape of the candidate is unimportant.
        init = min((lo + hi) / 2, max(first, lo))
        q = np.maximum(current, init)
        q[0] = init
        require(
            q.min() >= FLOOR and q.max() < 5.0 and np.diff(q).min() >= 0, "level bounds"
        )
        g = atoms(q)[0]
        cumul = np.cumsum(g * (~rad))
        r = g[loc + 1]
        obs = np.r_[
            np.cbrt(0.295 * cumul[loc[0]] ** 2 * r[0]),
            np.column_stack([cumul[loc[1:]], r[1:]]).ravel(),
        ]
        high_value = high(q[-1])[0]
        Z = cumul[-1] + high_value + constant
        ref = f * (w @ obs + slope * Z) + s @ (
            MAG * np.log(cumul[idx] / (K * curve.t[curve.i]))
        )
        log = np.bincount(idx, weights=s * MAG, minlength=count)
        log[loc[0]] += 2 * f * w[0] * obs[0] / 3
        # Jensen allocation from the suffix minima of the credit balance.
        credit = log / cumul
        balance = np.cumsum(credit)
        future = np.minimum.accumulate(balance[::-1])[::-1]
        debit = np.maximum(0.0, np.r_[0.0, balance[:-1]] - future)
        cost = debit * g * (~rad)
        cost[loc[0] + 1] = -f * w[0] * obs[0] / 3
        trans = np.zeros(count)
        trans[loc[1:]] = w[1::2] * f
        coeff = (np.cumsum((trans + credit)[::-1])[::-1] + slope * f + debit) * (~rad)
        coeff[loc[1:] + 1] = f * w[2::2]
        independent_allocation(g, rad, credit, debit, coeff, f * w, f * slope, loc)
        # Volume point has only its own log term.
        a, b = np.r_[coeff, slope * f], np.r_[cost, 0.0]
        diff, n = first_cell(
            np.r_[q, q[-1]], a, b, lambda t: evaluate(t[0]), lo, hi, budget
        )
        low, der = evaluate(FLOOR)
        top, _ = evaluate(5.0)
        checks = [
            abs(credit).sum(),
            b.sum(),
            np.dot(abs(a), low),
            der @ (abs(a) + b / top),
            sum(g[~rad]),
            sum(g[rad]),
            max(q),
        ]
        require(
            all(
                a <= b
                for a, b in zip(
                    checks, [80, 250, 1800, 460, 50, 151, 0.88], strict=True
                )
            )
            and max(low / top) < 3
            and abs(high_value) + abs(constant) < 60
            and w[0] < 0
            and max(abs(w)) < 45
            and len(g) == 2249,
            "support arithmetic",
        )
        return ref + diff, ref, n, checks

    return supports, slopes, count + 1


def upper(
    sky,
    case,
    mix,
    angle,
    baryon,
    budget=240,
    first=0.74,
    adjust=0.0,
    edges=BINS,
    refinement=1,
    knots=(LOW, HIGH),
    early=None,
):
    law = case["law"]
    scope = case["scope"]
    require(
        scope in ("local", "global", "none")
        and (angle == 0 if scope == "none" else angle > 0)
        and angle < 1400
        and abs(baryon) < 7000,
        "angular weight",
    )
    row = case["pair"]["up"]
    mu = row["m"]
    tv = case["tv"]
    if early is None:
        w, s, h, dt = direction(sky, case, mix, angle, adjust)
    else:
        w, s, h, dt, add = early
    keep = sky.z > FIRST
    curve = Curve(sky.z[keep], extra=sky.curve.nodes, order=12)
    fun, der, n = problem(
        curve, first, mu, row["levels"], "local" if scope == "none" else scope
    )
    require(
        edges[0] == FLOOR and edges[-1] == 5.0 and np.min(np.diff(edges)) > 0, "cover"
    )
    caps = []
    require(
        knots[0] == LOW and knots[-1] == HIGH and min(np.diff(knots)) > 0.0001,
        "scale cover",
    )
    for f in knots:
        rows = [
            fun(w, s[keep], h, lo, hi, f, budget)
            for lo, hi in zip(edges[:-1], edges[1:], strict=True)
        ]
        if early is not None:
            rows = [
                (row0[0] + add(hi), *row0[1:])
                for row0, hi in zip(rows, edges[1:], strict=True)
            ]
        caps.append(
            dict(
                values=[v for v, _, _, _ in rows],
                references=[r for _, r, _, _ in rows],
                cells=sum(j for _, _, j, _ in rows),
                audit=np.max([c for _, _, _, c in rows], axis=0).tolist(),
            )
        )
    m, b, f, ratio = surfaces(law, refinement)
    values = [max(k["values"]) for k in caps]
    slopes = np.diff(values) / np.diff(knots)
    require(
        max(abs(slopes)) < 1250
        and max(abs(der)) < 2
        and 0 <= h < 17
        and sum(abs(s)) < 300,
        "prefactors",
    )
    support = np.maximum.reduce(
        [
            v + d * (f - x)
            for v, d, x in zip(values[:-1], slopes, knots[:-1], strict=True)
        ]
    )
    increment = np.maximum((m - mu) * der[0], (m - mu) * der[1])
    ts = sky.target(law, tv, tv)
    tcost = w @ sky.curve.T * (147 / ts.rd) - angle * ts.t
    base = support + h * f * increment[:, None] - 2 * np.sqrt(angle * h * ratio) - tcost
    line = base + (b[None, :] - TARGET_B) * baryon
    u = line.max(axis=1)
    rates = -np.diff(u) / np.diff(m)
    # Each interval has its own affine matter term. Recheck the adjusted endpoints.
    rhs = (
        np.maximum(u[:-1] + rates * (m[:-1] - 0.30), u[1:] + rates * (m[1:] - 0.30))
        + 0.001
    )
    return dict(
        w=w,
        s=s,
        h=h,
        a=angle,
        wb=baryon,
        wm=rates,
        rhs=rhs,
        meta=dict(
            caps=caps,
            secants=slopes.tolist(),
            slopes=der.tolist(),
            slope=h,
            rate_range=[min(rates), max(rates)],
            atoms=n,
            first_shift=dt,
            upper=max(rhs),
            norm=sum(abs(s)),
            cost=tcost,
            alpha=angle,
            beta=baryon,
            blend=mix,
            increment=max(abs(increment)),
            tightest=int(np.argmax(rhs)),
        ),
    )
