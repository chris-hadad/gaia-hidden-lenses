"""Post-prediction reconstruction in covariance and precision coordinates."""

import numpy as np
from scipy.linalg import cholesky, cho_solve, eigh
from algebra import edges
from blocks import (
    disjoint,
    error,
    indices,
    inverse_frame,
    coordinates,
    folds,
    binary_rank,
    summary,
    ANCHORS,
)
from common import require


def sym(x):
    return (x + x.T) * 0.5


def shape(keys):
    # Outside the identity every within-key entry belongs to a short repeated block.
    first, j, k = edges(keys)
    repeat = [np.flatnonzero(keys == v) for v in np.unique(keys[j])]
    require(
        len(first) + len(k) == len(keys) and sum(len(a) - 1 for a in repeat) == len(j),
        "blocks",
    )
    return repeat


def diagonal(a, rep):
    b = np.diag(np.diag(a))
    for j in rep:
        b[np.ix_(j, j)] = a[np.ix_(j, j)]
    return b


def local_inverse(a, rep):
    lo = float(np.min(np.diag(a)))
    for j in rep:
        lo = min(lo, float(np.linalg.eigvalsh(a[np.ix_(j, j)])[0]))
    if lo <= 0:
        return None, lo
    b = np.diag(1 / np.diag(a))
    for j in rep:
        b[np.ix_(j, j)] = np.linalg.inv(a[np.ix_(j, j)])
    return sym(b), lo


def certify_rank(p, keys, size=161):
    fold = folds(keys)
    a, b = (indices(fold, x)[:size] for x in ANCHORS[-1])
    require(
        len(a) == len(b) == size and not set(keys[a]).intersection(keys[b]),
        "exact sample",
    )
    m = p[np.ix_(a, b)]
    return dict(
        dimension=size,
        modular_lower=binary_rank(m),
        second_lower=binary_rank(m, 1000000007),
    )


def estimate(m, keys, r, side=0):
    """Estimate missing short blocks with two complementary anchor partitions."""
    fold = folds(keys) // 2
    fill = np.zeros_like(m)
    rows = []
    for j in range(5):
        a, b, d, e = [(j + k) % 5 for k in range(1, 5)]
        ab = ((a, b), (d, e)) if not side else ((a, d), (b, e))
        h, x, y = indices(fold, [j]), indices(fold, ab[0]), indices(fold, ab[1])
        disjoint(keys, h, x, y)
        fit = inverse_frame(m[np.ix_(x, y)])
        s = fit[1]
        rec = dict(floor=float(s[r - 1]), following=float(s[r]), top=float(s[0]))
        if s[r - 1] <= 1e-11 * s[0]:
            return None, rows + [rec]
        left, w, right = coordinates(fit, m[np.ix_(h, y)], m[np.ix_(x, h)], r)
        u = left / w
        v = right / w[:, None]
        cand = u @ right
        # The asymmetry probes the opposite anchor orientation before averaging.
        lack = cand - cand.T
        rec.update(
            asym=float(np.linalg.norm(lack)),
            multipliers=[
                float(np.sqrt(1 + np.linalg.norm(t, ord=2) ** 2)) for t in (u, v)
            ],
        )
        rows.append(rec)
        masked = sym(cand) * (keys[h, None] == keys[h])
        fill[np.ix_(h, h)] = masked
    return fill, rows


def woodbury(base, x, sign, rep):
    """Invert base + sign X X^t, check every block and the small complement."""
    require(sign in (-1, 1), "sign")
    inv, floor = local_inverse(base, rep)
    if inv is None:
        return None, dict(block=floor)
    v = inv @ x
    a = np.eye(x.shape[1]) + sign * sym(x.T @ v)
    sm = float(np.linalg.eigvalsh(a)[0])
    info = dict(block=floor, small=sm)
    if sm <= 0:
        return None, info
    y = cho_solve((cholesky(a, lower=True), True), v.T)
    corr = sym(v @ y)
    return (inv - sign * corr, inv + sign * corr), info


def infinity(a):
    return float(np.linalg.norm(a, np.inf))


def examine(m, inv, keys, r, sign):
    """When sign is -1 the fitted matrix is a *downdate* of its block base."""
    rep = shape(keys)
    raw = diagonal(m, rep)
    off = sign * (m - raw)
    items = [estimate(sign * m, keys, r, k) for k in (0, 1)]
    info = dict(
        frames=[t[1] for t in items],
        rank=r,
        sign=sign,
        off_block=float(np.linalg.norm(off)),
        used_frames=sum(x is not None for x, _ in items),
    )
    fills = [x for x, _ in items if x is not None]
    if len(fills) == 2:
        info["anchor_discrepancy"] = error(fills[0], fills[1])
    # If neither frame works, keep an explicitly descriptive zero-fill spectral proposal only.
    fill = sum(fills) / len(fills) if fills else np.zeros_like(off)
    g = off + fill
    val, vec = eigh(g, subset_by_index=(len(g) - r, len(g) - 1), driver="evr")
    x = vec * np.sqrt(np.maximum(val, 0))
    gram = x @ x.T
    base = raw - sign * diagonal(gram, rep)
    proposal = base + sign * gram
    residual = m - proposal
    info.update(
        min_retained=float(val.min()),
        max_retained=float(val.max()),
        relative_off=float(np.linalg.norm(residual) / np.linalg.norm(off)),
        fill_residual=float(np.linalg.norm(g - gram)),
        max_row=infinity(residual),
        full=error(proposal, m),
        drop_repeats=float(np.linalg.norm(base - np.diag(base.diagonal()))),
        left_product=infinity(proposal @ inv - np.eye(len(inv))),
        right_product=infinity(inv @ proposal - np.eye(len(inv))),
    )
    pair, test = woodbury(base, x, sign, rep)
    info.update(test)
    if pair is None:
        return info, x, base, None
    adopted, wrong = pair
    info.update(
        inverse=error(adopted, inv),
        inverse_max_row=infinity(adopted - inv),
        wrong_sign=error(wrong, inv),
        direct_product=infinity(proposal @ adopted - np.eye(len(inv))),
        reverse_product=infinity(adopted @ proposal - np.eye(len(inv))),
    )
    diagonal_only, _ = woodbury(np.diag(base.diagonal()), x, sign, [])
    info["diagonal_only"] = (
        None if diagonal_only is None else error(diagonal_only[0], inv)
    )
    return info, x, base, adopted


def both(c, p, keys, r):
    first, x, d, pfit = examine(c, p, keys, r, 1)
    second, v, b, cfit = examine(p, c, keys, r, -1)
    ab = (indices(folds(keys), a) for a in ANCHORS[-1])
    s = np.linalg.svd(p[np.ix_(*ab)], compute_uv=False)
    report = dict(
        covariance=first,
        precision=second,
        exact=certify_rank(p, keys),
        precision_training=summary(s, [10, 24, r - 1, r, r + 1, 64, 128]),
    )
    rep = shape(keys)
    direct, _ = local_inverse(b, rep)
    if direct is not None:
        report["two_bases"] = error(direct, d)
    if pfit is not None and cfit is not None:
        report["cross_product"] = infinity(cfit @ pfit - np.eye(len(c)))
        report["shared_from_precision"] = error(cfit - direct, x @ x.T)
    # Unconditional feasibility for exact C follows separately by a positive
    # slack on D. Do not call a nearly positive Gram a PSD decomposition.
    return report, x, d, pfit, cfit


def misgroup(c, keys, z, r):
    """Two bad alternatives. Deleting all repeated links and merging redshift ties."""
    out = {}
    for label, ids in [
        ("split", np.arange(len(keys))),
        ("positions", np.unique(z, return_inverse=True)[1]),
    ]:
        a, b = (indices(folds(ids), w) for w in ANCHORS[-1])
        s = np.linalg.svd(c[np.ix_(a, b)], compute_uv=False)
        out[label] = dict(
            count=len(set(ids)),
            split_pairs=int(np.sum(keys[a, None] == keys[b])),
            next=float(s[r]),
            relative_tail=float(np.linalg.norm(s[r:]) / np.linalg.norm(s)),
        )
    return out
