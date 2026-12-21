"""Time response, indistinguishable normal matrices and absolute scales."""

from math import pi, sqrt
import numpy as np
from .common import require
from .fit_check import Instrument, ScanFit, validate
from .response import Pair, U, V, window, assemble, MAS, D


def other_weights(which):
    """Construct a signed perturbation orthogonal to every product of design columns."""
    w = window(which)
    ii, jj = np.triu_indices(w.x.shape[1])
    H = (w.weights[:, None] * w.x[:, ii] * w.x[:, jj]).T
    # c (t s) and s (t c) are exactly the same product.
    left, right = (ii == 0) & (jj == 3), (ii == 1) & (jj == 2)
    require(np.max(abs(H[left] - H[right])) < 1.0e-9, "clock cross product")
    _, sing, Vh = np.linalg.svd(H[~right], full_matrices=True)
    require(sing[-1] > 1.0e-8 * sing[0], "independent products")
    null = Vh[len(sing) :]
    P = 40.0
    scale = 0.50 * 5.5 / (2 * U * np.sin(pi * 5.5 / P))
    dates = w.times - 2017.5
    orbit = scale * np.exp(2j * pi * dates / P)
    # Difference the fitted x slope for a face-on circular orbit.
    raw = (orbit * np.exp(-1j * np.arctan2(w.slits[:, 1], w.slits[:, 0]))).real
    gradient = w.fit[2] * raw
    delta = null.T @ (null @ gradient)
    delta *= 0.85 / np.max(abs(delta))
    require(np.max(abs(H @ delta)) < 1.0e-8, "full constraint")
    windows = []
    checked = []
    for offset in (delta, -delta):
        q = window(which, multiplier=1 + offset)
        require(np.max(abs(q.normal - w.normal)) < 2.0e-8, "normal matrix")
        windows.append(q)
        independent = ScanFit(which, 1 + offset)
        result = independent.read((orbit * MAS)[None, :])[0] / MAS
        require(np.max(abs(q.fit[:4] @ raw - result)) < 1.0e-11, "physical response")
        checked.append(result)
    a, b = windows
    rel = np.linalg.norm(a.normal - b.normal) / np.linalg.norm(w.normal)

    def C(x):
        return x.noise @ x.noise.T

    cov = np.linalg.norm(C(a) - C(b)) / np.linalg.norm(C(w))
    require(
        rel < 1.0e-12 and cov < 1.0e-12 and np.max(abs(delta)) < 0.86, "same errors"
    )
    change = 1000 * U * (checked[0][2:] - checked[1][2:])
    require(np.max(abs(change)) > 0.001, "orbit changed")
    return dict(
        mission=which,
        delta=delta.tolist(),
        normal=float(rel),
        covariance=float(cov),
        times=len(dates),
        constraint_rank=len(sing),
        min_weight=float(1 - np.max(abs(delta))),
        velocities_ms=(np.array(checked)[:, 2:] * U * 1000).tolist(),
        change_ms=change.tolist(),
        size_ms=float(np.linalg.norm(change)),
    )


def perpendicular(z, d):
    return abs(z[:, 0] * d[:, 1] - z[:, 1] * d[:, 0]) / np.maximum(
        np.linalg.norm(d, axis=1), 1e-16
    )


def axes(w):
    # Per-coordinate minimizing time for position variance.
    C = w.noise @ w.noise.T
    return -np.diag(C[:2, 2:]) / np.diag(C[2:, 2:])


def calibration(p):
    T = p.span
    Z, G, H = np.split(p.motion, 3)
    Y = (G + H) / 2
    C = p.S
    d = Y - Z
    oh, og = axes(p.old), axes(p.new)
    dt = T + og - oh
    A = T * Z + og[:, None] * G - oh[:, None] * H
    actual = A / dt[:, None]
    vel = np.array([0.31, -0.16])
    straight = p.poly[1] @ vel / U
    require(np.max(abs(actual @ straight - vel)) < 1.0e-12, "retime")
    wrong = 1000 * (A @ straight / T - vel)

    def sd(m):
        return (1000 * np.sqrt(np.diag(m @ C @ m.T))).tolist()

    def corr(m, n):
        return (
            np.diag(m @ C @ n.T) / np.sqrt(np.diag(m @ C @ m.T) * np.diag(n @ C @ n.T))
        ).tolist()

    return dict(
        span=T,
        epochs=[(p.old.epoch + oh).tolist(), (p.new.epoch + og).tolist()],
        actual=dt.tolist(),
        old=sd(H),
        recent=sd(G),
        chord=sd(Z),
        both=sd(Y),
        difference=sd(d),
        retimed_chord=sd(actual),
        correlation_HZ=corr(H, Z),
        correlation_GZ=corr(G, Z),
        wrong_date_error_ms=wrong.tolist(),
        new_minus_chord=sd(G - Z),
        ignoring_covariance=np.hypot(sd(G), sd(Z)).tolist(),
    )


def circular(p, period):
    c = p.span * pi / period
    sin = np.sin(c) / c
    turn = np.cos(c)
    gain = sin / (turn - sin)
    # Conditional RMS over independent uniform inner rotations. The same J multiplies every fit.
    matrix = 0.5 * p.motion @ p.orbit(period)
    z, g, h = np.split(matrix, 3)
    y = (g + h) / 2
    d = y - z
    b = float((z * d).sum() / np.sum(d * d))
    rms = np.linalg.norm(z - b * d) * 1000 / sqrt(6)
    # An explicit physical frame for which the orthogonal projection leaks.
    phase = np.arange(720) * 2 * pi / 720
    frames = np.column_stack(
        [np.cos(phase), np.sin(phase), -np.sin(phase), np.cos(phase)]
    )
    motions = frames @ matrix.T
    chord, recent, old = np.split(motions, 3, axis=1)
    delta = (recent + old) / 2 - chord
    errors = perpendicular(chord, delta) * 1000
    j = int(np.argmax(errors))
    theta = phase[j]
    inst = Instrument(p.kind)
    light = 0.5 * 5.5 / (2 * U * np.sin(pi * 5.5 / period))
    coord = light * MAS * np.exp(1j * (theta + 2 * pi * inst.times / period))
    A = inst.read(coord[None, :])[0]
    check = np.r_[(A[4:6] - A[:2]) / p.span, A[6:8], A[2:4]] * U / MAS
    require(np.max(abs(check - motions[j])) < 1.0e-12, "physical")
    instant = U * light * 2 * pi / period
    u = np.column_stack([-np.sin(phase - c), np.cos(phase - c)]) * instant
    ideal = perpendicular(sin * u, (turn - sin) * u)
    require(ideal.max() < 1.0e-12 and abs(turn - sin) > 0.1, "instant")
    # Equal symmetric observing windows with perfect two-dimensional regressions.
    # A least-squares slope averages velocity with a parabolic rather than uniform kernel.
    loc = np.linspace(-1.6, 1.6, 51)
    dt = loc.reshape(1, -1)

    def fit(at):
        z = light * np.exp(1j * (phase[:, None] + 2 * pi * (dt + at) / period))
        return z.mean(axis=1), (z @ loc) / np.sum(loc * loc)

    x0, v0 = fit(-p.span)
    x1, v1 = fit(0)
    tangent = 0.5 * (v0 + v1)
    w = (x1 - x0) / p.span
    aligned = np.max(abs((tangent * w.conj()).imag))
    require(aligned < 1.0e-14, "symmetric windows")
    # Independent uncertainty passing through the ideal cancellation combination.
    Z, G, H = np.split(p.motion, 3)
    W = Z - gain * ((H + G) / 2 - Z)
    price = 1000 * np.sqrt(np.diag(W @ p.S @ W.T))
    return dict(
        P=period,
        ideal_factor=gain,
        ideal_filter_noise_ms=price.tolist(),
        actual_factor=b,
        minimum_rms_ms_per_coordinate=float(rms),
        symmetric_cross=float(aligned),
        phase_degrees=float(phase[j] * 180 / pi),
        leaked_ms=float(errors[j]),
        chord_ms=(chord[j] * 1000).tolist(),
        old_ms=(old[j] * 1000).tolist(),
        modern_ms=(recent[j] * 1000).tolist(),
        direction_signal_ms=float(np.linalg.norm(delta[j]) * 1000),
    )


def reuse():
    h, e, g = window("early"), window("short"), window("long")
    L = assemble((h, e, g))
    F = L @ L.T
    C = F[np.ix_([6, 7, 10, 11], [6, 7, 10, 11])]
    D = np.column_stack([-np.eye(2), np.eye(2)])
    actual = np.sqrt(np.diag(D @ C @ D.T))
    independent = np.sqrt(np.diag(C[:2, :2] + C[2:, 2:]))
    # Both long motions reuse the same H position.
    R = np.zeros((4, 12))
    R[:2, :2] = -np.eye(2) / 24.75
    R[:2, 4:6] = np.eye(2) / 24.75
    R[2:, :2] = -np.eye(2) / 26.25
    R[2:, 8:10] = np.eye(2) / 26.25
    x = R @ F @ R.T
    price = np.sqrt(np.diag(D @ x @ D.T))
    naive = np.sqrt(np.diag(x[:2, :2] + x[2:, 2:]))
    f = 1000 * U / MAS
    return dict(
        shared=int(len(set(e.ids) & set(g.ids))),
        proper_ms=(actual * f).tolist(),
        independent_ms=(independent * f).tolist(),
        chord_ms=(price * f).tolist(),
        naive_chord_ms=(naive * f).tolist(),
    )


def evaluate():
    result = dict(
        weights=[other_weights(k) for k in ("early", "short", "long")],
        correlation=reuse(),
        windows={},
        speed_kms=V / 100,
    )
    for k in ("short", "long"):
        p = Pair(k)
        row = dict(
            check=validate(p),
            noise=calibration(p),
            circles=[circular(p, r) for r in D["period_yr"]],
        )
        print(k, row, flush=True)
        result["windows"][k] = row
    for w in result["weights"]:
        print(w["mission"], w["normal"], w["covariance"], w["size_ms"])
    return result
