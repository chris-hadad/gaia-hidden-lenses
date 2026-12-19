"""Check the response hull by a second integration and by reprojecting the nuisance span."""

from itertools import product
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import ndtr
from common import require
from hull import simultaneous, T
from specific import second


def wedges(mu, c, t, d):
    # Use the second reference face as the outer variable after conditioning.
    # Neither Hermite expansion of a bivariate CDF nor strip inequalities here.
    sig = np.sqrt(c[1, 1])
    b = c[0, 1] / sig
    a = np.sqrt(c[0, 0] - b * b)
    nodes, weights = np.polynomial.legendre.leggauss(64)
    start = np.clip(-mu[:, 1] / sig, -10.0, 10.0)
    end = np.clip((d / t - mu[:, 1]) / sig, -10.0, 10.0)

    def mass(lo, hi, sloped):
        z = 0.5 * ((hi - lo)[:, None] * nodes + (hi + lo)[:, None])
        cut = (d[:, None] - t * (mu[:, 1, None] + sig * z)) if sloped else 0.0
        y = (mu[:, 0, None] + b * z - cut) / a
        return (
            (hi - lo)
            * 0.5
            * ((ndtr(y) * np.exp(-0.5 * z * z)) @ weights)
            / np.sqrt(2 * np.pi)
        )

    return mass(start, end, True) + mass(end, np.full(len(end), 10.0), False)


def integrate(c, pair, base, rows, tilt, order):
    # Face increments vary only with the matter and auxiliary coordinates.
    s = c[np.ix_([2, 3], [2, 3])]
    beta = np.linalg.solve(s, c[[2, 3], :] @ pair.T)
    rem = pair @ c @ pair.T - beta.T @ s @ beta
    v, w = np.polynomial.hermite.hermgauss(order)
    z = np.array(list(product(v, v))) @ cholesky(2 * s, lower=False)
    probabilities = np.outer(w, w).ravel() / np.pi
    acc = 0.0
    for i in range(0, len(z), 256):
        x = z[i : i + 256]
        cond = x @ beta
        changes = []
        for j, (slopes, cuts) in enumerate(rows):
            delta = pair[j] - slopes
            require(abs(delta[:, [0, 1, 4]]).max() < 1e-9, "constant remaining terms")
            heights = cuts[:, None] + delta[:, [2, 3]] @ x.T
            changes.append(np.maximum(heights.max(axis=0), base[j]))
        b = np.array(changes).T
        short = b - base
        t, d = tilt[2:]
        h = np.maximum(0.0, d - np.minimum(short[:, 0], short[:, 1] * t))
        acc += wedges(cond - b, rem, t, h) @ probabilities[i : i + 256]
    return float(acc)


def view(matrices, base, facets, credits, tilt, caps):
    p, q, x, y = base
    a, b = tilt[:2]
    shifts = np.array([caps[0] - a * caps[1], caps[1] - b * caps[0]]) / (1 - a * b)
    thresholds = np.array([x, y]) - shifts
    rows = []
    for i, (line, plain, other, limit, slope, *_) in enumerate(facets):
        active = credits[i] > caps[i] + 3e-6
        lowered = plain - (caps[i] * active - slope * shifts[1 - i])
        rows.append((line, lowered))
    estimates = []
    orders = (15, 31, 61)
    for c in [*matrices, np.mean(matrices, axis=0)]:
        vals = [
            integrate(c, np.stack((p, q)), thresholds, rows, tilt, n) for n in orders
        ]
        require(
            abs(vals[1] - vals[2]) < 0.00005 and min(vals) > 0.8,
            "conditional probability",
        )
        estimates.append(vals)
    return dict(orders=list(orders), estimates=estimates)


def run(data, c, mod, settings, proposals, hull):
    # Regenerate y in scale factor and use a different arithmetic path.
    keys, g, z, h, p = data
    y = second(np.array(z, float), np.array(h, float), mod)
    args, tilt, w = settings[1]
    cross = np.zeros((4, 5))
    cross[:, [0, 4]] = y.T @ w
    ans = simultaneous(mod, args, tilt, cross, verify=False, inspect_rule=view)
    sky = mod["prediction"].Sky(data)
    pair = proposals["linear_both"]
    item = sky.assemble(pair["pair"], "scaled", "release", "none")
    s = np.column_stack(
        [sky.forward(pair["pair"][i], "scaled")[2] for i in ("up", "down")]
    )
    # Use a QR projection after lower triangular whitening. Add a standardized
    # reading by a one-dimensional augmented least-squares problem for each mixture.
    factor = cholesky(c, lower=True)
    r = solve_triangular(factor, np.column_stack((s, sky.x, y)), lower=True)
    design = r[:, 2:-4]
    basis = np.linalg.qr(design)[0]
    signal = r[:, :2] - basis @ (basis.T @ r[:, :2])
    alternatives = r[:, -4:]
    original = item[0] - item[1][1] + signal.T @ signal
    require(abs(original - item[0]).max() < 1e-8, "original whitening")
    counts = np.array([i for i in product(range(5), repeat=4) if sum(i) == 4])
    extra = []
    for weights in counts / 4:
        t = np.sqrt(T) * alternatives @ weights
        den = np.sqrt(1.0 - t @ t)
        rhs = np.vstack([r[:, :2], t @ r[:, :2] / den])
        x = np.vstack([design, t @ design / den])
        adjusted = rhs - x @ np.linalg.lstsq(x, rhs, rcond=None)[0]
        extra.append(adjusted.T @ adjusted - signal.T @ signal)
    top = extra[np.argmax(counts[:, 1])] + hull["majorant"] * np.eye(2)
    floor = float(min(np.linalg.eigvalsh(top - u)[0] for u in extra))
    val = mod["likelihood"].certified(original + top, pair["weights"], pad=0.0003)
    err = abs(val["dual"] - hull["upper"]["dual"])
    require(len(counts) == 35 and floor > 0 and err < 1e-9, "interior comparison")
    return dict(**ans, count=len(counts), floor=floor, difference=err)
