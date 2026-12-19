"""One conditional rule for an unknown redshift response in the convex hull of four cases."""

import numpy as np
from common import require
from model import sym
from comparison import covariance_allowance
from price import NAMES
from specific import derivative, second
from joint_gain import discounts, evaluate

T = 0.90
CREDIT = (0.0011, 0.0006)


def variation(matrices):
    """Whiten about the first covariance. Bound the TV cost of mixture interpolation."""
    r = np.linalg.cholesky(sym(matrices[0]))
    f = np.linalg.inv(r)
    values = [sym(f @ a @ f.T) for a in matrices]
    radius = max(float(np.linalg.norm(a - b)) for a in values for b in values)
    # Each endpoint has the independent numerical error guarantee. Interpolate
    # computed matrices first and transport the original entry errors separately.
    diam = radius + 1e-6
    require(diam < 0.01, "excessive interpolation")
    loss = 0.5 * (diam / (1 - diam)) ** 2
    return dict(diameter=radius, allowance=loss)


def inspect(mod, rows, v, w, T, D, c, g):
    """Independently bracket each unadjusted contact in the other coordinate."""
    sd = np.sqrt(np.sum((rows @ c) * rows, axis=1))
    sv = np.sqrt(v @ c @ v)
    rho = rows @ c @ v / (sd * sv)
    slope, cut = T * sv / sd, D / sd
    alpha = w * sv / sd

    def probability(y, n):
        return mod["boundary"].integrate(-g - alpha * y, y, rho, slope, cut, alpha, n)

    lo, hi = np.full_like(sd, -1.65), np.full_like(sd, 4.0)
    require(
        min(probability(lo, 48)[1]) > 0 and max(probability(hi, 48)[1]) < 0,
        "tangent bracket",
    )
    for _ in range(33):
        m = (lo + hi) * 0.5
        keep = probability(m, 48)[1] > 0
        lo = np.where(keep, m, lo)
        hi = np.where(keep, hi, m)
    p, grad = probability(lo, 80)
    err = float(max(abs(probability(hi, 48)[0] - p)))
    cr = (1 + slope * rho) / np.sqrt(1 + 2 * slope * rho + slope * slope)
    require(
        min(alpha) > 0.019
        and min(g) > 0.1
        and max(abs(rho)) < 0.08
        and max(abs(cr)) < 0.82
        and min(sd) > 0.97
        and max(abs(grad)) < 1.0e-8
        and err < 1.0e-9
        and max(p) < 0.0499994
        and min(p) > 0.04999,
        "tangent",
    )
    return dict(
        contacts=len(sd),
        probability=float(max(p)),
        check=err,
        min_g=float(min(g)),
        minimum_slope=float(min(alpha)),
        maximum_corner=float(max(abs(cr))),
    )


def simultaneous(
    mod, args, tilt, overlaps, verify=True, caps=CREDIT, inspect_rule=None
):
    corner = mod["corner"]
    v, up, down, guards, _, _ = args
    h = overlaps[2]
    # Correct using one fixed covariance vector even at the other three vertices.
    matrices = [
        sym(v + T * (np.outer(h, h) - np.outer(h, a) - np.outer(a, h)))
        for a in overlaps
    ]
    guards_arithmetic = [covariance_allowance(v, m) for m in matrices]
    tv = variation(matrices)
    require(
        max(row["tv"] for row in guards_arithmetic) + tv["allowance"] < 4e-6,
        "joint error",
    )
    r = corner.reference(matrices[2], up, down)
    a, b, t, d = tilt
    k = 1 - a * b
    p = r[0][0] - a * r[1][0]
    q = r[1][0] - b * r[0][0]
    envelope = []
    maxima = []
    checks = []
    for ref, own, other, w, ratio, height in (
        (r[0], p, q, a, t, d),
        (r[1], q, p, b, 1 / t, d / t),
    ):
        rows = k * ref[2] - w * other
        idx = int(np.argmin(np.linalg.norm(rows - own, axis=1)))
        require(np.linalg.norm(rows[idx] - own) < 1e-10, "reference")
        values = []
        for c in matrices:
            sd = np.sqrt(np.sum((rows @ c) * rows, axis=1))
            sv = np.sqrt(other @ c @ other)
            rho = rows @ c @ other / (sd * sv)
            g = corner.tangent(w * sv / sd, rho, ratio * sv / sd, height / sd)
            values.append(k * ref[3] + sd * g)
            if verify:
                checks.append(inspect(mod, rows, other, w, ratio, height, c, g))
        high = np.max(values, axis=0)
        maxima.append(high[idx])
        envelope.append((rows, high, other, w, ref[3], ratio, height))
    x, y = np.linalg.solve([[1.0, a], [b, 1.0]], maxima)
    facets = [
        (rows, high - w * threshold, other, threshold, w, s, ratio, height)
        for (rows, high, other, w, s, ratio, height), threshold in zip(
            envelope, (y, x), strict=True
        )
    ]
    credits = [
        np.minimum.reduce([discounts(c, f, i) for c in matrices])
        for i, f in enumerate(facets)
    ]
    if inspect_rule is not None:
        return inspect_rule(matrices, (p, q, x, y), facets, credits, tilt, caps)
    vals = []
    for c, arith in zip(matrices, guards_arithmetic, strict=True):
        prepared = ((c, *args[1:]), (p, q, x, y), facets, credits, arith)
        vals.append(evaluate(mod, prepared, tilt, caps, verify=verify))
    return dict(
        interpolation=tv,
        vertices=vals,
        contacts=checks,
        guaranteed=min(item["lower"] for item in vals),
        thresholds=[float(x), float(y)],
    )


def ceiling(data, mod, prior, proposals, y):
    # The same shape pair. Eliminate the free levels separately for each
    # response, using an update to the unaugmented profiled precision.
    sky = mod["prediction"].Sky(data)
    pair = proposals["linear_both"]
    lam = pair["weights"]
    ans = sky.report(pair["pair"], "scaled", "release", "none")
    gram, _, _, _, _, d, _, _ = sky.assemble(pair["pair"], "scaled", "release", "none")
    score = sky.p @ d
    b = y.T @ score
    norm = sky.prof.gram(y)
    require(
        np.max(abs(b)) < 0.4
        and max(norm.diagonal()) < 0.15
        and ans["max_completed_mag"] < 0.2,
        "pair",
    )
    add = [
        T * np.outer(v, v) / (1 - T * z)
        for v, z in zip(b, norm.diagonal(), strict=True)
    ]
    top = add[1]
    extra = max(max(np.linalg.eigvalsh(t - top)) for t in add)
    amount = float(np.ceil(extra * 1e6 + 1) / 1e6)
    g = gram + top + amount * np.eye(2)
    proof = mod["likelihood"].certified(g, lam, pad=0.0003)
    return dict(
        majorant=amount,
        margin=float(amount - extra),
        upper=proof,
        norm=float(np.max(norm.diagonal())),
        max_component=float(np.max(abs(b))),
    )


def run(data, mod, prior, settings, proposals, verify=True):
    z, h = np.array(data[2], float), np.array(data[3], float)
    y = derivative(z, h)
    independent = second(z, h, mod)
    args, tilt, w = settings[1]
    cross = np.zeros((len(NAMES), 5))
    cross[:, [0, 4]] = y.T @ w
    require(
        np.max(abs((y - independent).T @ w)) < 1e-10 and np.all(abs(cross) < 0.5),
        "cross covariances",
    )
    out = simultaneous(mod, args, tilt, cross, verify=verify)
    out.update(ceiling(data, mod, prior, proposals, y))
    return out
