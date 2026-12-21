"""A full-distribution upper bound for the unrounded absolute projected motion."""

from math import sqrt, log, exp
import numpy as np
from .common import require
from .distance import ceiling
from .sky import bank, LO, HI, OPTIONS, TAU, U

DELTA = 0.0001
N = 256 * 32768
WIDTH = 0.006
K = 1500
SEEDS = {"long": [9212601, 9212602], "short": [9212611, 9212612]}
BURN = 3.0e-8 / 0.97


def generate(sky, prob, seed, arm):
    rng = np.random.default_rng(seed)
    counts = np.zeros(K + 2, dtype=np.int64)
    frequencies = np.zeros(len(OPTIONS), dtype=np.int64)
    cum = np.cumsum(prob, axis=1)
    for j in range(256):
        block = 32768
        mark = bank(rng, block)
        valid, node, poly, frame, phase, noise = mark
        choice = np.sum(rng.random((block, 1)) >= cum[node, :-1], axis=1)
        reports = poly @ sky.outer[arm].T + noise @ sky.p.chol.T
        for g, (P, b, J) in enumerate(OPTIONS[1:], 1):
            idx = choice == g
            if idx.any():
                reports[idx] += J * sky.inner(frame[idx], phase[idx], P, b)
        pos = reports[:, 4:6]
        radius = np.linalg.norm(pos, axis=1)
        ok = valid & (radius >= LO) & (radius <= HI)
        frequencies += np.bincount(choice[ok], minlength=len(OPTIONS))
        y = reports[ok] @ sky.p.motion.T
        z, g, h = np.split(y, 3, axis=1)
        # Do not expose the direction or the aperture coordinate in this view.
        scale = np.sqrt(radius[ok]) / (TAU * U)
        test = np.linalg.norm(g, axis=1) * scale <= 1.5
        d = 0.5 * (g + h) - z
        mag = np.linalg.norm(d, axis=1)
        require(min(mag) > 0, "zero vector")
        scalar = abs(z[:, 0] * d[:, 1] - z[:, 1] * d[:, 0]) * scale / mag
        cells = np.where(test, np.minimum((scalar / WIDTH).astype(np.int64), K), K + 1)
        counts += np.bincount(cells, minlength=K + 2)
        if (j + 1) % 64 == 0:
            print(sky.p.kind, arm, j + 1, counts.sum(), flush=True)
    accepted = int(frequencies.sum())
    require(accepted == counts.sum() and accepted > 0.96 * N, "count")
    hidden = 1.0 - frequencies[0] / accepted
    cap = float(hidden + sqrt(-log(DELTA) / (2 * accepted)) + BURN + 1.0e-8)
    return dict(
        arm=arm,
        seed=seed,
        n=accepted,
        hidden=float(hidden),
        cap=cap,
        counts=counts.tolist(),
        types=frequencies.tolist(),
    )


def schur(pair):
    # Condition on X, G and the velocity difference D. Keep Z.
    Z, G, H = np.split(pair.motion, 3, axis=0)
    C = np.vstack((Z, np.eye(8)[4:6], G, 0.5 * (G + H) - Z))
    V = C @ pair.S @ C.T
    residual = V[:2, :2] - V[:2, 2:] @ np.linalg.solve(V[2:, 2:], V[2:, :2])
    direct = np.linalg.inv(np.linalg.inv(V)[:2, :2])
    require(np.max(abs(direct - residual)) < 1.0e-12, "conditional")
    sigma = sqrt(np.linalg.eigvalsh(residual)[0]) * (1 - 1.0e-9)
    normalized = sigma * sqrt(8000) / (TAU * U)
    r = WIDTH / normalized
    u = (1.5 * r) ** 2
    bias = sqrt(3 / 32 * r**4 * exp(u) * (2 + 4 * u + u * u))
    # Overflow uses the unconditional Z error before applying the speed and position masks.
    for w in pair.windows:
        require(np.linalg.norm(w.operator[:2], axis=(0, 2)).sum() < 2.1, "fit bound")
    # Both positions respond to a common drift, plus accelerations, light and error.
    mean = U * (0.123 + (2 * 2.1 * (1.50 + 1e-6 * 28**2 / 2)) / pair.span)
    bound = WIDTH * K * TAU * U / sqrt(HI)
    sd = sqrt(np.linalg.eigvalsh(V[:2, :2])[-1])
    require(bound > mean and sd < 0.045, "tail")
    # Include stars entering from beyond the expanded proposal.
    overflow = (exp(-0.5 * ((bound - mean) / sd) ** 2) + 1.0e-18) / 0.97
    return dict(
        eigenvalues=np.linalg.eigvalsh(residual).tolist(),
        conditional_kms=sigma,
        normalized=normalized,
        reconstruction=bias,
        max_mean=mean,
        overflow_begin=bound,
        sd=sd,
        overflow=overflow,
    )


def solve(rows, obs):
    p, q = [np.array(z["counts"]) / z["n"] for z in rows]
    m = p + q
    kept = m > 0
    Q = 0.5 * np.sum((p[kept] - q[kept]) ** 2 / m[kept])
    charges = [-log(DELTA) / z["n"] for z in rows]
    a = 3 * sum(sqrt(c) for c in charges)
    b = float(Q + 4 * sum(charges) / 3 + 1.0e-8)
    upper = (a + sqrt(a * a + 4 * b)) / 2
    # Convert a bound on the approximate categorical distribution to one
    # on the true conditional cells, then undo the true Gaussian binning.
    cost = sqrt(BURN) + sqrt(obs["overflow"]) + obs["reconstruction"] + 1e-8
    H2 = 0.8 * (upper + 2 * cost) ** 2
    ok = all(z["cap"] <= 0.2 for z in rows)
    return dict(
        empirical=float(Q),
        linear=a,
        constant=b,
        upper_root=upper,
        per_arm=cost,
        squared=H2,
        admissible=ok,
        ceiling_800=ceiling(H2, 800) if ok else None,
    )
