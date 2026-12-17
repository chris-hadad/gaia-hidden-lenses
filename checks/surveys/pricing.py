"""A uniform upper bound for any one normalized calibration contrast. Also check shared shifts."""

import numpy as np
from scipy.optimize import minimize
from common import require
from comparison import Experiment, Case, bounded_solution
from independent import alternative, acoustic, mirrored
from rivals import dual_geometry, dual
from trial import grid


def base(data, rec):
    p, c, z, g, ids = data
    model = Experiment(p, c, z, g, ids, Case())
    x = model.x
    h = x.T @ p @ x
    require(model.spec.law == "matter" and model.spec.metric == "release", "law")
    pair = rec["pair"]
    cross = alternative(z, grid())
    S, M, coeff = [], [], []
    for k in ("up", "down"):
        row = pair[k]
        require(row["sign"] == k and row["m"] >= 0.288, "narrow witness")
        a, d, e = cross(
            row, dict(law="matter", metric="release", floor=0.288, tau=0.00225)
        )
        b, order = acoustic("release")
        M.append(np.r_[np.linalg.solve(np.linalg.cholesky(b), a[order]), e])
        _, _, move, _ = model.nuisance(a, d)
        S.append(d)
        coeff.append(move)
    Y = np.transpose(S)
    beta = np.transpose(coeff)
    residual = Y + x @ beta
    require(abs(beta).max() < 0.25 and abs(residual).max() < 0.2, "range")
    r = x.T @ (p @ residual)
    require(np.linalg.norm(r) < 1e-7, "profiling")
    G = np.array(M) @ np.transpose(M) + residual.T @ p @ residual
    require(np.max(abs(G - rec["G"])) < 1e-7, "base metric")
    return G, h, beta, np.linalg.norm(r)


def centered(h):
    u = h.sum(axis=1)
    return h - np.outer(u, u) / u.sum()


def bars(h, beta, tau, n):
    # For any v and direction u, bound (u'z)^2 by approximating beta*u by a smaller range.
    a = centered(h)
    phi = np.arange(n) * np.pi / n
    lines = np.column_stack([np.cos(phi), np.sin(phi)])
    limits = []
    for v in lines:
        w = beta @ v
        trial = bounded_solution(a, -a @ w, 0.0, tau)
        trial += ((w - trial) @ h).sum() / h.sum()
        diff = w - trial
        cap = diff @ h @ diff + (np.ptp(trial) / tau) ** 2
        require(abs(diff).max() < 0.3, "candidate range")
        limits.append(np.sqrt(max(0.0, cap) + 0.000002) + 0.00001)
    return lines, np.array(limits)


def cover(h, beta, tau, size=1024, n=36):
    lines, limits = bars(h, beta, tau, n)
    angles = np.arange(size) * np.pi / size
    unit = np.column_stack([np.cos(angles), np.sin(angles)])
    normal = np.column_stack([-unit[:, 1], unit[:, 0]])
    delta = np.pi / (2 * size)
    # Unit vectors in the cell are within delta in Euclidean norm.
    denom = abs(lines @ unit.T) - delta - 1.0e-9
    r = np.min(limits[:, None] / np.where(denom > 0, denom, 1.0e-20), axis=0)
    require(np.min(limits) > 1.0e-6 and np.max(r) < 2, "angle cover")
    heights = r**2 * (1 + delta)
    mats = heights[:, None, None] * (
        unit[:, :, None] * unit[:, None, :]
        + delta * normal[:, :, None] * normal[:, None, :]
    )
    return mats, float(r.max())


def best_weights(G):
    def objective(x):
        return dual(G, np.exp(x), 512)

    sol = minimize(objective, [-0.25, 0.7], method="BFGS")
    return np.exp(sol.x)


def price(data, rec, tau, size=1024, n=36, weights=None):
    G, h, beta, err = base(data, rec)
    U, cap = cover(h, beta, tau, size, n)
    M = U + 0.5 * (G + G.T) + np.eye(2) * 0.00005
    require(cap < 2.0, "price range")
    if weights is None:
        weights = best_weights(M[np.argmax(U[:, 1, 1])])
        for _ in range(3):
            tips = [dual(x, weights, 512) for x in M]
            weights = best_weights(M[np.argmax(tips)])
    vals = np.array([dual(x, weights) for x in M])
    j = np.argmax(vals)
    alt = mirrored(M[j], weights)
    ranges = np.array([dual_geometry(u) for u in M])
    require(
        abs(alt - vals[j]) < 1e-8
        and np.min(ranges) > 0.3
        and max(weights) < 5
        and abs(ranges[:, :2]).max() < 4
        and ranges[:, :2].sum(axis=1).max() < 6,
        "sector certificate",
    )
    return dict(
        sigma=tau,
        angles=size,
        bars=n,
        weights=list(weights),
        center_error=err,
        max_length=cap,
        upper=float(vals[j] + 0.00001),
        check=abs(vals[j] - alt),
        height_min=float(min(ranges[:, -1])),
        maximum_total=float(ranges[:, :2].sum(axis=1).max()),
    )


def metric_gradient(G, weights):
    m = np.zeros((2, 2))
    for i, j in [(0, 0), (1, 1), (0, 1)]:
        e = np.zeros((2, 2))
        e[i, j] = 1.0e-5
        m[i, j] = (dual(G + e, weights, 512) - dual(G - e, weights, 512)) / 2.0e-5
    return (m + m.T) / 2


def signed(data, rec, e):
    # Recompute the shared target and the two rivals. Save no group vector.
    G, h, beta, err = base(data, rec)
    a = centered(h)
    L = len(h)
    v = np.zeros((L, 3))
    equip = G
    for _ in range(5):
        w = best_weights(equip)
        deriv = metric_gradient(equip, w)

        def objective(x):
            y = x.reshape(L, 3) * 0.01
            diff = y[:, 1:] - y[:, :1] - beta
            p = a @ diff @ deriv
            return 0.5 * np.sum(p * diff), 0.01 * np.column_stack(
                [-p.sum(axis=1), p]
            ).ravel()

        r = minimize(
            objective,
            v.ravel(),
            jac=True,
            bounds=[(-e * 100, e * 100)] * (L * 3),
            method="L-BFGS-B",
            options={"maxiter": 500, "ftol": 1e-13, "gtol": 1e-12},
        )
        v = np.clip(r.x.reshape(L, 3), -e * 100, e * 100)
        y = np.clip(0.01 * v, -e, e)
        diff = y[:, 1:] - y[:, :1] - beta
        diff -= (h @ diff).sum(axis=0) / h.sum()
        require(
            abs(y).max() <= e and abs(diff).max() < 0.1 and err < 1e-7, "shared target"
        )
        equip = G + diff.T @ h @ diff
    U = equip + np.eye(2) * 0.00005
    w = best_weights(U)
    val = dual(U, w)
    alt = mirrored(U, w)
    require(abs(val - alt) < 1e-8, "joint price")
    return dict(
        radius=e,
        upper=val + 0.00001,
        weights=w.tolist(),
        gram=U.tolist(),
        check=abs(val - alt),
        converged=bool(r.success),
        geometry=list(dual_geometry(U)),
    )
