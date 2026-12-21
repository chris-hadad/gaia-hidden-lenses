"""Supplementary experiment with only the first star observed in the old mission."""

from math import sqrt, pi, log
import numpy as np
from .common import require
from .fit_check import Instrument
from .sky import Sky, OPTIONS, NODES, bank, MAS
from .readback import code, gate

SEED = 19188549
SIZE = 32768
BLOCKS = 160
ROLES = (0.0, 0.05, 0.25, 0.5, 1.0)
OLD = 0.20
FAILURE_TILTS = [0.005, 0.015, 0.03, 0.05, 0.08, 0.11, 0.16, 0.20]
KIND = "long"


def anchor_cov(inst):
    K = np.column_stack([-np.eye(2), inst.sep * np.eye(2)])
    # Per-star recent noise. True colour deviations are independent between the two stars.
    g = inst.new
    corr = g.B @ g.chromatic
    colour = 0.085**2 * np.outer(corr, corr)
    B = (g.B * g.rms**2) @ g.B.T + colour
    D = g.cov
    require(
        np.max(abs(D - 1.76 * (B - colour) - 2 * colour)) < 1e-12, "star correlation"
    )
    old = inst.old.cov[:2, :2] / 1.76 + OLD**2 * np.eye(2)
    H = old + K @ B @ K.T
    opposite = -0.5 * K @ D
    # Differential trend assigned to A. No spurious trend in the extrapolated B.
    shared = np.vstack([inst.old.trend[:2], g.trend])
    return np.block([[H, opposite], [opposite.T, D]]) + shared @ shared.T


def transformed(r, role):
    # r is the noiseless relative fit. Apply a different weight to the early position only.
    # role = .4 for the wide motion, 1 for inner A, 0 for inner B with the sign absorbed.
    y = r[:, [0, 1, 4, 5, 6, 7]].copy()
    y[:, :2] = role * r[:, :2] + (1 - role) * (r[:, 4:6] - 26.25 * r[:, 6:8])
    return y


def mark_rows(sky, L, rng, n):
    valid, node, poly, frame, phase, noise = bank(rng, n)
    base = [transformed(poly @ B.T, 0.4) + noise[:, :6] @ L.T for B in sky.outer]
    yield valid, node, 0, base
    template = None
    for j, (P, b, J) in enumerate(OPTIONS[1:], 1):
        if template != (P, b):
            unit = sky.inner(frame, phase, P, b)
            primary = transformed(unit, 1.0)
            secondary = transformed(unit, 0.0)
            template = P, b
        for col, offset in ((j, primary), (j + 24, secondary)):
            yield valid, node, col, [v + J * offset for v in base]


def tables(count, seed, verbose=True):
    sky = Sky(KIND)
    inst = Instrument(KIND)
    L = np.linalg.cholesky(anchor_cov(inst)) / MAS
    rng = np.random.default_rng(seed)
    cells = np.zeros((2, NODES, 49, 1200), dtype=np.int32)
    for j in range(count):
        for valid, node, col, views in mark_rows(sky, L, rng, SIZE):
            for arm, v in enumerate(views):
                # No old slope is supplied. Two empty slots are omitted by the four-component fit.
                y = np.insert(v, [2, 2], 0.0, axis=1) * MAS
                active, clean = gate(y)
                seen = valid & active
                y[~clean, 6:] = np.nan
                label = code(inst, y[seen], True)
                require(np.array_equal(clean[seen], label < 1056), "speed loss")
                total = np.bincount(label + node[seen] * 1200, minlength=NODES * 1200)
                cells[arm, :, col] += total.reshape(NODES, 1200).astype(np.int32)
        if verbose and (j + 1) % 16 == 0:
            print("one old position", j + 1, count, flush=True)
    mass = cells.sum(axis=3)
    lost = cells[:, :, :, 1056:].sum(axis=3)
    require(
        np.array_equal(mass[:, :, 1:25], mass[:, :, 25:])
        and np.array_equal(lost[:, :, 1:25], lost[:, :, 25:]),
        "same modern observations",
    )
    return cells


def challenge(data, rule, at):
    # Two specified nulls assessed at the A-only threshold, kept fixed across both.
    t = np.array(FAILURE_TILTS)
    first = OPTIONS.index((80, 0.10, 0.50))
    res = []
    n = BLOCKS * SIZE
    eps = sqrt(-log(1.0e-5) / (2 * n)) + 3.0e-8
    for r in (0.5, 1.0):
        counts = data[0].sum(axis=0)
        active = 0.82 * counts[0] + 0.18 * (
            (1 - r) * counts[first] + r * counts[first + 24]
        )
        table = np.r_[0.80 * active, 0.2 * active.sum()]
        f = np.exp(-np.outer(t, rule))
        M = (f @ table + eps * np.ptp(f, axis=1) * n) / table.sum() + 2e-8
        bound = 800 * np.log(M) + 0.5 * (at["tau"] * t) ** 2 + at["threshold"] * t
        res.append(
            dict(
                role=r,
                mean=float(table @ rule / table.sum()),
                mass=float(table.sum()),
                M=M.tolist(),
                lower=max(0.0, -float(np.expm1(min(0.0, min(bound)))) - 2e-8),
            )
        )
    return res


def test_units(seed=30019, n=9000):
    """Construct the missing position from the two separate fitted signals in mas."""
    from .profiles import Profile

    sky = Sky(KIND)
    inst = Instrument(KIND)
    rng = np.random.default_rng(seed)
    # Check exact noiseless application for both possible perturbed stars.
    radius = 1.1
    x = radius * MAS * np.exp(2j * pi * inst.times / 52)
    wide = (0.27 + 0.14j) * inst.times + (0.004 - 0.002j) * inst.times**2
    free = (13 - 20j) * inst.times - 3.2
    w_fit = inst.read(wide[None, :])[0]
    f = inst.read(x[None, :])[0]
    for role in (0, 1):
        A = inst.read((free + 0.4 * wide + role * x)[None, :])[0]
        B = inst.read((free - 0.6 * wide - (1 - role) * x)[None, :])[0]
        pseudo = A[:2] - B[4:6] + 26.25 * B[6:8]
        test = transformed(w_fit[None, :], 0.4) + transformed(f[None, :], role)
        np.testing.assert_allclose(test[0], np.r_[pseudo, A[4:] - B[4:]], atol=1e-10)
    # Independent construction from each random innovation.
    h = inst.old
    g = inst.new
    K = np.column_stack([-np.eye(2), 26.25 * np.eye(2)])
    B = np.column_stack([g.B * g.rms * sqrt(0.88), g.B @ g.chromatic * 0.085])
    zero = np.zeros((4, len(h.t) + 2))
    W = np.block(
        [
            [
                h.B[:2] * h.rms,
                np.eye(2) * OLD,
                np.zeros_like(K @ B),
                K @ B,
                K @ (g.B * g.rms * sqrt(0.12)),
                h.trend[:2],
            ],
            [zero, B, -B, np.zeros_like(g.B), g.trend],
        ]
    )
    C = anchor_cov(inst)
    np.testing.assert_allclose(W @ W.T, C, atol=1e-12)
    # Check actual censor on the extrapolated motion, and no use of H slope.
    sets = mark_rows(sky, np.linalg.cholesky(C) / MAS, rng, n)
    stats = Profile(sky.p)
    for valid, node, col, views in sets:
        for table in views:
            y = np.insert(table, [2, 2], 0.0, axis=1)
            y[:, 2:4] = rng.normal(size=(len(y), 2)) * 1.0e4
            _, clean = gate(y * MAS)
            observed = y.copy()
            observed[~clean, 6:] = np.nan
            np.testing.assert_array_equal(
                code(inst, observed * MAS, True), stats.summarize(observed)["profile4"]
            )
    return float(np.max(abs(W @ W.T - C)))
