"""Independent checks on quadrature, score budgets, exact signs and covariance actions."""

from fractions import Fraction
from decimal import Decimal, localcontext
import numpy as np
from scipy.linalg import cholesky, cho_solve
from common import require
from profiles import MAG, BAO, Curve
from trial import grid
from layers import geometry, separate
from algebra import basis
from independent import alternative
from reference import bao


def moments(n):
    x, w = np.polynomial.legendre.leggauss(n)
    require(min(w) > 0 and max(abs(x)) < 1, "Gauss signs")
    return max(
        float(
            abs(
                sum(
                    Fraction(v) / 2 * Fraction(u) ** k
                    for u, v in zip(x, w, strict=True)
                )
                - Fraction((k + 1) % 2, k + 1)
            )
        )
        for k in range(2 * n)
    )


def layer_check(t, m, q, w, s, first, level):
    # Reassemble the Jensen coefficients without allocating individual matches.
    # Unmatched debits from a prefix are the running lower envelope of the partial credit.
    initial, lev, A, B, values = separate(
        t, m, q, w, s, first, initial=level, floor=level
    )
    pts, rad, i, mid, _ = geometry(t.z, first)
    g = values(lev)[0]
    scale = np.sqrt(0.31 / m)
    y = g * scale
    # Prefix errors multiply intervals only. Heights have their own point terms.
    require(
        np.count_nonzero(rad) == 7 and y[~rad].sum() < 50 and y[rad].sum() < 151,
        "height accounting",
    )
    cumulative = (y * (~rad)).cumsum()
    h = np.searchsorted(pts, BAO)
    loc = h[0]
    vol = (0.295 * cumulative[loc] ** 2 * y[loc + 1]) ** (1 / 3)
    logs = np.bincount(i, weights=MAG * s, minlength=len(cumulative))
    logs[loc] += 2 * w[0] * vol / 3
    balance = np.cumsum(logs / cumulative)
    # For a cell i, debit transport across its left edge from all later negative
    # terms equals balance_before minus the lowest subsequent balance, if positive.
    before = np.r_[0.0, balance[:-1]]
    future = np.minimum.accumulate(balance[::-1])[::-1]
    debit = np.maximum(0.0, before - future)
    # Unmatched negative amounts at the origin also cross earlier cells already
    # covered by this same running-min formula.
    other_B = debit * y * (~rad)
    other_B[loc + 1] = -w[0] * vol / 3
    # Credits surviving to the end plus negative charges have the known derivative at reference.
    raw = np.zeros(len(g))
    raw[h[1:]] = w[1::2]
    grad = np.cumsum((raw + logs / cumulative)[::-1])[::-1] * (~rad)
    grad[h[1:] + 1] = w[2::2]
    grad[loc + 1] = w[0] * vol / (3 * y[loc + 1])
    dx = np.sum(abs(A * g - B - grad * y))
    db = np.sum(abs(other_B - B))
    # Guarded level interval. Relative atom movements and log movements are bounded.
    require(dx < 1e-7 and db < 1e-7 and 0 < initial < 500, "layer consistency")
    v0, d0 = values([0.41])
    v1, d1 = values([5.0])
    require(
        np.max(v0 / v1) < 3 and np.min(lev) >= 0.41 and np.max(lev) <= 0.88,
        "level span",
    )
    linear_norm = np.sum(abs(A) * v0)
    derivative_norm = np.sum(d0 * (abs(A) + B / v1))
    require(
        derivative_norm < 354
        and linear_norm < 629
        and B.sum() < 198
        and np.sum(abs(logs / cumulative)) < 63
        and np.sum(abs(s)) < 223,
        "arithmetic bounds",
    )
    return dict(
        scaled_gradient_error=dx,
        reconstructed_debit_error=db,
        linear=linear_norm,
        sum_cost=B.sum(),
        derivative=derivative_norm,
        cell_count=len(g),
        max_rate_mass=np.sum(abs(logs / cumulative)),
        total_variation=float(abs(s).sum()),
    )


def layers_check(z, plan, rise):
    m = plan["m"]
    q = np.array(plan["q"])
    first = plan["first"]
    v, w = rise[:2]
    k = z > first
    t = Curve(z[k], grid())
    checks = []
    edges = [plan["low"], *plan["bins"], 5.0]
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        u = min((a + b) / 2, max(0.76, a))
        checks.append(layer_check(t, m, q, w, v[k], first, u))
    return {k: max(r[k] for r in checks) for k in checks[0]}


def arithmetic(ref):
    t, lev, y, b = ref
    # Separate integration at a few levels including both outer guards.
    alt = alternative(t.z, [])
    err = 0.0
    for i in (0, 100, 188, 333, 543, len(lev) - 1):
        q = np.full(15, lev[i])
        a, d, _ = alt(
            dict(sign="up", levels=q, m=0.28, b=0.02244), dict(law="none", floor=0.28)
        )
        err = max(err, max(abs(t.T + a - y[i])), max(abs(b[i] - d)))
    require(err < 1.0e-10, "falling integrals")
    return float(err)


def exact_signs(z, s):
    v = np.rint(s * 1.0e9).astype(np.int64)
    require(
        np.max(abs(s - v / 1.0e9)) < 1.0e-12 and abs(v).sum() < 1500 * 10**9,
        "score scale",
    )
    sums = {}
    for t, a in zip(z, v, strict=True):
        key = round(float(t) * 100000)
        require(t == key / 100000 and key > 0, "redshift grid")
        sums[key] = sums.get(key, 0) + int(a)
    early = 0
    # Verify all strict suffixes by directed down-rounding of the rational sum.
    with localcontext() as ctx:
        ctx.prec = 50
        ctx.rounding = "ROUND_FLOOR"
        late = Decimal(0)
        for key in sorted(sums, reverse=True):
            if key > 20000:
                late += Decimal(-sums[key]) / Decimal(key)
                require(late >= 0, "late sign")
    for key in sorted(sums):
        early += sums[key]
        require(early >= 0, "prefix")
    require(early == 0, "intercept")


def rays(data, mask, rise, ref, plan, s, row, args):
    p, c, z, g, ids = data
    x = basis(g)
    u, w, h, b = rise[:4]
    wm = plan["wm"]
    a = np.array(plan["w"])
    require(
        abs(u.sum()) < 1e-8 and w[0] < 0 and np.max(a) <= 0 and -1500 < wm < 0,
        "directions",
    )
    require(
        np.max(abs(x.T @ h)) < 1.0e-10 and np.max(abs(x.T @ u)) < 1.0e-8,
        "guard membership",
    )
    totals = x.astype(np.int64).T @ np.rint(s * 1.0e9).astype(np.int64)
    A = abs(totals).sum() / 2.0e9
    require(A == row["weights"]["exposure"], "price magnitude")
    if not (plan["eps"] or plan["price"]):
        require(not totals.any(), "free cancellation")
    elif plan["pair"]:
        require(np.count_nonzero(totals) == 2 and totals.sum() == 0, "pair response")
    exact_signs(z, s)
    V = np.stack([u, s, h], axis=1)
    require(np.linalg.matrix_rank(V) == 3, "contrast dimension")
    C = args[0]
    U = np.diag(1 / np.sqrt(C.diagonal()))
    ev = np.linalg.eigvalsh(U @ C @ U)
    require(ev.min() > 0.09 and ev.max() < 3.0, "reduced law")
    B = np.array(bao.covariance("release", True), float)
    ac = np.zeros((7, 13))
    ac[0] = w
    ac[3] = a
    ac[5, 1:3] = b
    ac[6, -1] = 1.0
    mag = np.zeros((7, len(z)))
    mag[1] = u
    mag[4] = s
    mag[5] = h
    den = np.zeros(7)
    den[2] = 1
    den[3] = wm
    full = ac @ B @ ac.T + mag @ c @ mag.T + np.outer(den, den) * 0.00225**2
    full[4, 4] += (A * plan["price"]) ** 2
    require(np.max(abs(full[:5, :5] - C)) < 1e-8, "joint covariance")
    scaled = np.diag(1 / np.sqrt(full.diagonal()))
    full_eig = np.linalg.eigvalsh(scaled @ full @ scaled)
    require(full_eig.min() > 0.01, "full law")
    return (ac, mag, den, full), dict(
        eigen_min=ev.min(),
        eigen_max=ev.max(),
        with_guards=full_eig.min(),
        max_weight=abs(s).max(),
        rank=3,
    )


def check_actions(p, c, held):
    L = cholesky(p, lower=True)
    out = {}
    for name, pairs in held.items():
        w = np.column_stack(pairs)
        require(w.shape[0] == len(p), "width")
        if name == "diagonal":
            y = cho_solve((L, True), np.eye(len(p))).diagonal()
            diff = np.max(abs(w.T @ ((y - c.diagonal())[:, None] * w)))
            require(diff < 1e-9, "diagonal")
            out[name] = dict(error=diff)
        else:
            y = cho_solve((L, True), w)
            error = np.linalg.norm(p @ y - w, axis=0) + np.linalg.norm(
                1.0e-12 * (np.abs(p) @ abs(y)), axis=0
            )
            diff = np.max(abs(w.T @ (c @ w - y)))
            require(diff < 1.0e-8 and max(error) < 1.0e-6, "variance actions")
            out[name] = dict(error=diff, residual=max(error))
    return out
