"""Budget checks for the analytic inequalities and the reduced covariance."""

from fractions import Fraction
import json
import numpy as np

from profiles import Curve, MAG, BAO
from audit3 import load_data
from certified import cuts
from common import HERE, regular, require
from layers3 import geometry, separate
from trial import grid
from joint3 import joint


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


def layer_check(t, m, q, w, s):
    # Reassemble the Jensen coefficients without allocating individual matches.
    # Unmatched debits from a prefix are the running lower envelope of the partial credit.
    initial, lev, A, B, values = separate(t, m, q, w, s, 0.15)
    pts, rad, i, mid, _ = geometry(t.z, 0.15)
    g = values(lev)[0]
    scale = np.sqrt(0.31 / m)
    y = g * scale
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
    v0, d0 = values([0.525])
    v1, d1 = values([5.0])
    require(
        np.max(v0 / v1) < 2.6 and np.min(lev) > 0.525 and np.max(lev) < 5, "level span"
    )
    linear_norm = np.sum(abs(A) * v0)
    derivative_norm = np.sum(d0 * (abs(A) + B / v1))
    require(
        derivative_norm < 2500
        and linear_norm < 2000
        and B.sum() < 600
        and np.sum(abs(logs / cumulative)) < 200
        and np.sum(abs(s)) < 500,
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


def verify():
    ids, z, h, p = load_data()
    plan = json.loads(regular(HERE / "step-score.json"))
    result, args = cuts(z, p, plan)
    C, up, down, _, s1, s2 = args
    t = Curve(np.array(z)[np.array(z, float) > 0.15], grid())
    stats = layer_check(
        t,
        plan["m_rise"],
        np.array(plan["q"]),
        np.array(plan["ac_rise"]),
        s1[np.array(z, float) > 0.15],
    )
    # Recheck the covariance by solving just three inverse actions. No full inverse here.
    y = np.array(z, float)
    e = ((y > 0.1) & (y <= 0.15)).astype(float)
    b = ((y > 0.44) & (y <= 0.58)).astype(float)
    e = e / e.sum() - b / b.sum()
    V = np.column_stack((s1, s2, e))
    solution = np.linalg.solve(p, V)
    gram = V.T @ solution
    error = np.linalg.norm(p @ solution - V, axis=0) + np.linalg.norm(
        1e-12 * (np.abs(p) @ np.abs(solution)), axis=0
    )
    residual = solution.T @ p @ solution - gram
    require(
        np.max(abs(gram[:2, :2] - C[np.ix_([1, 4], [1, 4])])) < 1e-9
        and np.max(abs(residual)) < 1e-9
        and np.max(error) < 1e-7,
        "covariance actions",
    )
    s = np.sqrt(C.diagonal())
    bound = np.max(abs(np.linalg.eigvalsh(C / np.outer(s, s))))
    floor = np.min(np.linalg.eigvalsh(C / np.outer(s, s)))
    require(
        floor > 0.1 and bound < 3 and max(abs(s2)) < 50 and sum(abs(s2)) < 800,
        "condition",
    )
    base, groups = joint(C, up, down, args[3], *result["tilt"], verbose=True)
    reports = {}
    for label, group, idx, core in zip(
        ["rise", "fall"], groups, [[1, 2], [3]], base[:2], strict=True
    ):
        X, _, other, _, tilt, _, _ = group
        std = np.sqrt(np.sum((X @ C) * X, axis=1))
        r = (X @ C @ other) / std / np.sqrt(other @ C @ other)
        alpha = tilt * np.sqrt(other @ C @ other) / std
        cond = np.sqrt(
            core @ C @ core - np.sum((C @ core)[idx] ** 2 / C.diagonal()[idx])
        )
        require(
            std.min() > 0.5
            and std.max() < 2
            and np.max(abs(r)) < 0.5
            and alpha.min() > 0.02
            and alpha.max() < 0.25
            and cond > 0.5,
            "wedge ranges",
        )
        reports[label] = dict(
            sd_min=std.min(),
            sd_max=std.max(),
            abs_correlation_max=max(abs(r)),
            alpha_min=min(alpha),
            alpha_max=max(alpha),
            conditional=cond,
        )
    orders = {str(n): moments(n) for n in (8, 12, 16, 18)}
    require(max(orders.values()) < 1e-14, "moment check")
    return dict(
        moment=orders,
        layer=stats,
        solve_residual=error.tolist(),
        gram_error=float(abs(residual).max()),
        variance_condition=[floor, bound],
        wedge=reports,
        rank=int(np.linalg.matrix_rank(gram)),
        max_falling_total=float(abs(s2).sum()),
    )
